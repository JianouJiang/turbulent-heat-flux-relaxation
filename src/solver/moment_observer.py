"""Accumulation of the moments from which the heat-flux budgets are formed.

At every sampling time the state of the simulation is copied to a double-precision copy of the solver
(`MomentObserver`), which recomputes the pressure and its parts and returns plane averages of every product the
budgets need (`raw_moments`). The copy only reads: nothing it computes feeds back into the time advancement, so a
single-precision run has double-precision statistics of single-precision fields. Every primitive is evaluated with
the discretisation of the solver itself, and no budget term is defined as a residual. Only plane-averaged profiles
leave the device.

`pressure_parts` returns the fluctuating pressure split in two ways: volume + wall reflection + harmonic, and
rapid + slow (+ harmonic). `channel_moments.heat_flux_budget` (in src/) turns the time-averaged moments into the
terms of the budget; data/README.md lists the moments.
"""
import gc

import torch

import pressure_split as PS
from channel_response import thomas_solve
from controlled_scalar import ControlledScalarDNS


def ddy_centre(fc, hf, wall_lo=0.0, wall_hi=0.0):
    """d/dy at cell centres of a centre variable with given wall values."""
    ny = fc.shape[-1]
    g = torch.zeros(fc.shape[:-1] + (ny + 1,), dtype=fc.dtype, device=fc.device)
    g[..., 0] = (fc[..., 0] - wall_lo) / hf[0]
    g[..., 1:ny] = (fc[..., 1:] - fc[..., :-1]) / hf[1:ny]
    g[..., ny] = (wall_hi - fc[..., -1]) / hf[ny]
    return 0.5 * (g[..., :-1] + g[..., 1:])


def pressure_parts(s,retain_mean=False):
    """Fluctuating pressure fields of the present state, each with its wall-normal gradient at the two walls:
    'v' free-space (volume) solution, 'w' wall reflection, 'h' harmonic. Also returns the nonlinear terms and
    velocities, the time derivatives of u and v, and the residual of the identity rapid + slow = projection
    pressure."""
    Nu,Nv,Nw,u,v,w=s.nonlinear()
    p=PS.split_pressure(s,Nu,Nv,Nw,u,w,v,thomas_solve)
    rhs=p['rhs_r']+p['rhs_s'];flat=rhs.reshape(-1,s.ny);kappa=torch.sqrt(s.KX**2+s.KZ**2).expand(s.nx,s.nz,1).reshape(-1)
    y=s.yc;dist=abs(y[:,None]-y[None,:]);volume=torch.zeros_like(flat)
    for start in range(0,len(flat),256):
        kk=kappa[start:start+256];safe=kk.clamp_min(1e-20)
        kernel=-torch.exp(-safe[:,None,None]*dist)/(2*safe[:,None,None])
        out=torch.einsum('mij,mj,j->mi',kernel.to(s.cdt),flat[start:start+256],s.hc.to(s.cdt));out[kk==0]=0
        volume[start:start+256]=out
    pv=s.to_phys(volume.reshape_as(rhs)).real;pv-=pv.mean((0,1))
    if retain_mean:
        # The plane-mean pressure mode contributes to the covariances and is kept:
        # Neumann inverse with fixed volume-mean gauge, assigned to the volume
        # pressure; its wall reflection is zero in this convention.
        zero_rhs=PS.total_source(s,Nu,Nv,Nw);zero_rhs[0,0,0]=0
        zero_hat=thomas_solve(s.pois,zero_rhs)[0,0]
        zero_hat-=torch.sum(s.hc*zero_hat)/s.hc.sum()
        pv+=zero_hat.real[None,None]/s.nxz
    kk=kappa.reshape(s.nx,s.nz,1)
    vlo=-.5*torch.sum(torch.exp(-kk*(y-y[0]+s.hf[0]))*rhs*s.hc,-1)
    vhi=.5*torch.sum(torch.exp(-kk*(y[-1]-y+s.hf[-1]))*rhs*s.hc,-1)
    vlo[0,0]=vhi[0,0]=0
    boundary=lambda a:torch.fft.ifft2(a,dim=(0,1)).real
    fields=dict(v=(pv,boundary(vlo),boundary(vhi)),
                w=(p['pr']+p['ps']-(pv-pv.mean((0,1))),-boundary(vlo),-boundary(vhi)),
                h=(p['ph'],boundary(p['g_lo']),boundary(p['g_hi'])))
    total=sum(x[0] for x in fields.values());phat=s.to_spec(total.to(s.cdt))
    ut=s.to_phys(Nu-1j*s.KX*phat+s.nu*s.tri_apply(s.lc_a,s.lc_b,s.lc_c,s.u)).real
    vt=s.f2c(s.to_phys(Nv-s.dy_c2f(phat)+s.nu*s.tri_apply(s.lf_a,s.lf_b,s.lf_c,s.v)).real)
    return fields,(Nu,Nv,Nw,u,v,w),(ut,vt),PS.identity_residual(s,p,Nu,Nv,Nw,thomas_solve)


def raw_moments(s, key, pressure, momentum, derivatives):
    """Plane averages of the products needed for the heat-flux budget of scalar `key`, as numpy arrays."""
    if s.precision != 'double':
        raise ValueError('the moments require double precision fields')
    Nu, Nv, Nw, u, vf, w = momentum
    v = s.f2c(vf)
    velocities = (u, v, w)
    k = s.sc[key]['spec'].kf
    phi = s.to_phys(s.phi[key])
    mean = lambda a: a.mean((0, 1))
    dxv = lambda a: s.to_phys(1j*s.KX*s.to_spec(a.to(s.cdt))).real
    dzv = lambda a: s.to_phys(1j*s.KZ*s.to_spec(a.to(s.cdt))).real
    gtheta = (s.to_phys(1j*(s.KX+k)*s.phi[key]),
              ddy_centre(phi, s.hf), s.to_phys(1j*s.KZ*s.phi[key]))
    total_p = sum(pressure[name][0] for name in ('v','w','h'))
    wt = s.to_phys(Nw-1j*s.KZ*s.to_spec(total_p.to(s.cdt))
                   +s.nu*s.tri_apply(s.lc_a, s.lc_b, s.lc_c, s.w)).real
    # Include the imposed unit pressure-gradient acceleration in the raw
    # derivative. It cancels upon ensemble recentering of flux storage.
    velocity_t = (derivatives[0]+1., derivatives[1], wt)
    d = s.sc[key]
    rhs = s.scalar_nonlinear(key, u, vf, w)+s.alpha*(
        s.tri_apply(d['a'], d['b'], d['c'], s.phi[key])+d['wall_src'])
    # With a prescribed plane mean, d_t<phi>_xz = 0. The mean heating that
    # holds it follows from this condition on the mean scalar alone,
    # independently of the heat-flux budget. The finite Runge-Kutta impulses
    # are recorded separately.
    imposed = torch.zeros_like(phi)
    sp = d['spec']
    if sp.src_u != 0:
        imposed += complex(sp.src_u)*(s.gamma if sp.src_u_gamma else 1.)*(u-s.ub if sp.src_u_minus_mean else u)
    if sp.src_y is not None:
        imposed += torch.as_tensor(sp.src_y,device=s.device,dtype=s.cdt)
    controller = -rhs[0, 0]/s.nxz if key in getattr(s, 'control', {}) else torch.zeros(s.ny,device=s.device,dtype=s.cdt)
    source = imposed+controller
    theta_t = s.to_phys(rhs)+controller
    m = dict(u=torch.stack([mean(a) for a in velocities]), theta=mean(phi),
             ut=torch.stack([mean(a) for a in velocity_t]), thetat=mean(theta_t),
             source=mean(source),
             u_theta=torch.stack([mean(a*phi) for a in velocities]),
             ut_theta=torch.stack([mean(a*phi) for a in velocity_t]),
             u_thetat=torch.stack([mean(a*theta_t) for a in velocities]),
             u_source=torch.stack([mean(a*source) for a in velocities]),
             grad_theta=torch.stack([mean(a) for a in gtheta]),
             scalar_second_real=mean(phi.real.square()),
             scalar_second_imag=mean(phi.imag.square()),
             scalar_second_cross=mean(phi.real*phi.imag))
    m['uu'] = torch.stack([torch.stack([mean(a*b) for b in velocities]) for a in velocities])
    m['uu_theta'] = torch.stack([torch.stack([mean(a*b*phi) for b in velocities]) for a in velocities])
    m['u_grad_theta'] = torch.stack([torch.stack([mean(a*g) for g in gtheta]) for a in velocities])
    gu, gut, tgu, gsq = [], [], [], []
    for i, a in enumerate(velocities):
        gradients = (dxv(a), s.dy_f2c(vf) if i == 1 else ddy_centre(a, s.hf), dzv(a))
        gu.append(torch.stack([mean(g) for g in gradients]))
        gut.append(torch.stack([mean(g*t) for g, t in zip(gradients, gtheta)]))
        tgu.append(torch.stack([mean(g*phi) for g in gradients]))
        gsq.append(torch.stack([mean(g*g) for g in gradients]))
    m.update(grad_u=torch.stack(gu), grad_u_grad_theta=torch.stack(gut), theta_grad_u=torch.stack(tgu))
    # Second moments of the velocity gradient, so that the dissipation rate of turbulent kinetic
    # energy, nu (<d_j u_i d_j u_i> - <d_j u_i><d_j u_i>), is available for scaling the rates.
    m['grad_u_square'] = torch.stack(gsq)
    m['scalar_gradient_real_square'] = sum(mean(g.real.square()) for g in gtheta)
    m['scalar_gradient_imag_square'] = sum(mean(g.imag.square()) for g in gtheta)
    m['scalar_gradient_cross'] = sum(mean(g.real*g.imag) for g in gtheta)
    # Moments for the temperature-variance budget.
    # Velocity-weighted second moments of the envelope give the turbulent transport of
    # the variance; the products of the envelope with its own time derivative and with the
    # source give the variance storage and source terms. Component products are kept separate
    # so that packed real pairs (ref scalars: member 0 real part, member 1 imaginary part) and
    # complex envelopes (kf != 0: 0-mode and 2k-mode) are both recoverable after averaging.
    m['u_scalar_second_real'] = torch.stack([mean(a*phi.real.square()) for a in velocities])
    m['u_scalar_second_imag'] = torch.stack([mean(a*phi.imag.square()) for a in velocities])
    m['u_scalar_second_cross'] = torch.stack([mean(a*phi.real*phi.imag) for a in velocities])
    for label, field in (('thetat', theta_t), ('source', source)):
        m['scalar_'+label+'_rr'] = mean(phi.real*field.real)
        m['scalar_'+label+'_ii'] = mean(phi.imag*field.imag)
        m['scalar_'+label+'_ri'] = mean(phi.real*field.imag)
        m['scalar_'+label+'_ir'] = mean(phi.imag*field.real)
    records=[r for r in getattr(s,'controller_records',[]) if r['key']==key]
    if records:
        m['rk_source']=sum(r['impulse'] for r in records)/s.dt
        m['rk_u_source']=sum(r['stage_plane_velocity']*r['impulse'] for r in records)/s.dt
    else:
        m['rk_source']=torch.zeros_like(m['theta'])
        m['rk_u_source']=torch.zeros_like(m['u_theta'])
    for name, (p, lo, hi) in pressure.items():
        faces = torch.empty((*p.shape[:-1], s.ny+1), device=s.device, dtype=p.dtype)
        faces[..., 0], faces[..., -1] = lo, hi
        faces[..., 1:-1] = (p[..., 1:]-p[..., :-1])/s.hf[1:-1]
        gp = (dxv(p), .5*(faces[..., 1:]+faces[..., :-1]), dzv(p))
        m.update({name+'_p': mean(p), name+'_grad_p': torch.stack([mean(g) for g in gp]),
                  name+'_p_theta': mean(p*phi),
                  name+'_p_grad_theta': torch.stack([mean(p*g) for g in gtheta]),
                  name+'_theta_grad_p': torch.stack([mean(phi*g) for g in gp])})
    return {name: value.detach().cpu().numpy() for name, value in m.items()}


class MomentObserver:
    """Double-precision copy of the solver used only to evaluate the moments of the present state."""

    def __init__(self,evolution,specs,keep_factors=False):
        self.s=ControlledScalarDNS(evolution.g,evolution.re,evolution.dt,evolution.pr,specs,device=evolution.device,precision='double')
        if not keep_factors:
            del self.s.visc
            self.s.Nphi_o={}
        self.s.set_control(getattr(evolution,'control',{}))
        gc.collect()
        if self.s.device.type=='cuda':torch.cuda.empty_cache()

    def copy_state(self,e):
        s=self.s
        for name in ['u','v','w']:getattr(s,name).copy_(getattr(e,name))
        for key in s.scalar_keys:s.phi[key].copy_(e.phi[key])
        s.gamma=e.gamma;s.ub=e.ub;s.dt=e.dt
        s.controller_records=[{key:value.to(dtype=torch.complex128) if torch.is_tensor(value) else value for key,value in r.items()} for r in getattr(e,'controller_records',[])]

    def sample(self,e,keys=None):
        self.copy_state(e);s=self.s
        pressure,momentum,derivatives,identity=pressure_parts(s,retain_mean=True)
        # Rapid and slow pressures as well. They are not added again to the
        # balance, whose pressure decomposition is v+w+h.
        Nu,Nv,Nw,u,v,w=momentum
        split=PS.split_pressure(s,Nu,Nv,Nw,u,w,v,thomas_solve)
        wall=torch.zeros((s.nx,s.nz),device=s.device,dtype=torch.float64)
        pressure['r']=(split['pr'],wall,wall)
        pressure['s']=(split['ps']+pressure['v'][0].mean((0,1)),wall,wall)
        raw={key:raw_moments(s,key,pressure,momentum,derivatives) for key in (keys or s.scalar_keys)}
        diagnostics=dict(pressure_identity=identity,observer_divergence=s.divergence_norm(),evolution_divergence=e.divergence_norm(),CFL=e.cfl())
        return raw,diagnostics
