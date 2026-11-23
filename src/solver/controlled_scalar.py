"""Scalars whose plane-mean profile is prescribed.

For the prescribed-profile pairs the wall-normal mean temperature profile of each member is imposed. After every
Runge-Kutta stage the plane mean of each controlled scalar is reset to its prescribed profile, and the impulse this
takes is recorded together with the plane-mean velocity of that stage, so that the heating it represents, and its
covariance with the velocity, enter the budgets as measured terms. The control acts on the plane mean only and
adds no fluctuating source. The velocity algorithm is unchanged.
"""
import torch
from channel_dns import MultiScalarChannelDNS
from channel_response import thomas_solve


class ControlledScalarDNS(MultiScalarChannelDNS):
    def set_control(self,means):
        self.control={key:torch.as_tensor(value,device=self.device,dtype=self.cdt) for key,value in means.items()}
        if any(v.shape!=(self.ny,) for v in self.control.values()):raise ValueError('full wall-normal mean required')
        self.controller_records=[]

    def step(self,prime=False):
        for ks in range(3):
            g,z=self.RK_G[ks],self.RK_Z[ks];ak=g+z;ck=.5*ak*self.dt
            Nu,Nv,Nw,up,vf,wp=self.nonlinear()
            Nphi={key:self.scalar_nonlinear(key,up,vf,wp) for key in self.scalar_keys}
            if prime and ks==0:
                self.Nu_o,self.Nv_o,self.Nw_o=Nu.clone(),Nv.clone(),Nw.clone();self.Nphi_o={key:v.clone() for key,v in Nphi.items()}
            rhs=torch.zeros((self.S,self.nx,self.nz,self.ny),device=self.device,dtype=self.cdt)
            rhs[0]=self.u+ck*self.nu*self.tri_apply(self.lc_a,self.lc_b,self.lc_c,self.u)+self.dt*(g*Nu+z*self.Nu_o)
            rhs[0,0,0]+=ak*self.dt*self.nxz
            rhs[1]=self.w+ck*self.nu*self.tri_apply(self.lc_a,self.lc_b,self.lc_c,self.w)+self.dt*(g*Nw+z*self.Nw_o)
            rhs[2,:,:,:self.ny-1]=self.v+ck*self.nu*self.tri_apply(self.lf_a,self.lf_b,self.lf_c,self.v)+self.dt*(g*Nv+z*self.Nv_o)
            for i,key in enumerate(self.scalar_keys):
                d=self.sc[key];lap=self.tri_apply(d['a'],d['b'],d['c'],self.phi[key])
                rhs[3+i]=self.phi[key]+ck*self.alpha*lap+2*ck*self.alpha*d['wall_src']+self.dt*(g*Nphi[key]+z*self.Nphi_o[key])
            sol=thomas_solve(self.visc[ks],rhs);us,ws=sol[0],sol[1];vs=sol[2,:,:,:self.ny-1]
            div=(1j*self.KX*us+1j*self.KZ*ws+self.dy_f2c(vs))/(ak*self.dt);div[0,0,0]=0
            p=thomas_solve(self.pois,div)
            self.u=us-ak*self.dt*1j*self.KX*p;self.w=ws-ak*self.dt*1j*self.KZ*p;self.v=vs-ak*self.dt*self.dy_c2f(p)
            self.p_last=p;self.Nu_o,self.Nv_o,self.Nw_o=Nu,Nv,Nw
            for i,key in enumerate(self.scalar_keys):
                self.phi[key]=sol[3+i];self.Nphi_o[key]=Nphi[key]
                if key in getattr(self,'control',{}):
                    mean=self.phi[key][0,0]/self.nxz;impulse=self.control[key]-mean
                    self.phi[key][0,0]=self.control[key]*self.nxz
                    # Save full signed complex profiles, not just a controller norm.
                    self.controller_records.append(dict(stage=ks,key=key,substep_dt=ak*self.dt,impulse=impulse.detach().clone(),effective_mean_source=(impulse/(ak*self.dt)).detach().clone(),stage_plane_velocity=torch.stack([self.u[0,0].real,self.f2c(self.v[0,0].real),self.w[0,0].real]).detach().clone()/self.nxz))
