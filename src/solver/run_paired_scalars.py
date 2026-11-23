"""Driver of the simulations: one velocity field carrying a set of passive scalars, with accumulated moments.

    python3 src/solver/run_paired_scalars.py --experiment pairs --seed 1 --mode production \\
        --tag realization_1 --seconds 43000

An experiment is a set of thermal configurations carried by one velocity realization at Pr = 0.71. The first
three produced the records of this repository:

  pairs             the nine pairs at kh = 2. Eight prescribed-profile pairs with mean profiles
                    sin(m pi (y + 1)/2), m = 1 to 8: uniform members `ref1` ... `ref8` (packed two to a field,
                    `ref1_2` ... `ref7_8`) and modulated members `dev1` ... `dev8`; the heated wall, uniform
                    (`wall_ref`) and modulated (`wall_dev`); and conventional heating (`F1`).
  wavenumber_sweep  the prescribed profiles m = 1 and 6 and the heated wall at kh = 0.5, 1, 2 and 4.
  wall_wavenumbers  the heated wall at kh = 0.5 n, n = 1 ... NMAX (--nmax, default 12).
  long_waves        all eight prescribed profiles at kh = 0.25 and 1, the profile m = 1 and the heated wall at
                    longer waves still, and a volumetric source modulated along the flow.
  second_reynolds   a set for another Reynolds number: the heated wall at six wavenumbers, the profile m = 1 at
                    four and m = 2 at one, a modulated volumetric source at two, and their uniform members.
  short_box         the profiles m = 1 and 6 and the heated wall at kh = 0.5, 1 and 2, meant for a box 2 pi x pi
                    as a check of the box and of waves longer than the box.

Every experiment also carries conventional heating (`F1`: uniform wall heat flux and uniform volumetric heating).
The friction Reynolds number, the box and the grid are arguments. A scalar whose streamwise wavenumber is not a
multiple of 2 pi / L_x is carried as an envelope exp(ikx) phi with phi periodic in the box.

A run has three phases: development of the velocity field from a perturbed mean profile (--velocity-time),
development of the scalars (--scalar-time) and averaging (--average-time), all in h/u_tau. With --restart-from the
velocity field is taken instead from the final checkpoint of an earlier run, interpolated to the grid of this run
if the grids differ, and the first phase is skipped; --transfer-scalars takes the scalar fields from that
checkpoint too (same experiment required), which is how the grid, time-step and precision checks were made.

During averaging the moments are sampled every --sample-interval and accumulated in blocks of --block-samples
samples. The complete state (fields, Runge-Kutta history, accumulators, partial block) is saved at every block
boundary and when the wall-clock limit of the job (--seconds) approaches; running the same command again resumes.
Output, in <output-dir>/<tag>/: `raw_moments.npz` and `result.json` (read by src/channel_moments.py; described in
data/README.md), and the checkpoints `state.ckpt` (resumable state, removed at the end) and `fields.ckpt`.

--mode short runs a fixed, small number of steps (20 + 30 + 10) with the same code path: a test of memory and
speed on the production grid, or of the installation on a small grid (--device cpu). No coefficient is fitted
anywhere in this file.
"""
from pathlib import Path
import argparse, datetime, gc, hashlib, json, sys, time, traceback
import numpy as np
from scipy.interpolate import CubicSpline
import torch

HERE = Path(__file__).resolve().parent
for _p in (HERE.parent, HERE):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
from channel_dns import MultiScalarChannelDNS, Grid, ScalarSpec, conventional_heating  # noqa: E402
from channel_response import thomas_solve  # noqa: E402
from controlled_scalar import ControlledScalarDNS  # noqa: E402
from moment_observer import MomentObserver  # noqa: E402
from channel_moments import heat_flux_budget  # noqa: E402

PR = .71
SOURCES = ('run_paired_scalars.py', 'moment_observer.py', 'controlled_scalar.py', 'channel_dns.py', 'channel_response.py',
           'pressure_split.py', '../channel_moments.py')


def tag_of(kh):
    return ('k' + repr(float(kh)).rstrip('0').rstrip('.')).replace('.', 'p')


def basis_profiles(y):
    return np.sin(np.arange(1, 9)[:, None] * np.pi * (y + 1) / 2)


# ---------------------------------------------------------------------------------------------------------------
# thermal configurations of each experiment: (list of ScalarSpec, {name: prescribed mean profile})
# ---------------------------------------------------------------------------------------------------------------
def pairs_specifications(g, re):
    """The nine pairs at kh = 2 and conventional heating."""
    grid = g.build(); y = grid['yc']; basis = basis_profiles(y); specs, control = [], {}
    for j in range(4):
        name = f'ref{2 * j + 1}_{2 * j + 2}'; specs.append(ScalarSpec(name, (f'm{2 * j + 1}', f'm{2 * j + 2}')))
        control[name] = basis[2 * j] + 1j * basis[2 * j + 1]
    for j in range(8):
        name = f'dev{j + 1}'; specs.append(ScalarSpec(name, (f'm{j + 1}',), kf=2.)); control[name] = basis[j]
    specs.extend([ScalarSpec('wall_ref', ('wall',), wall_lo=1.), ScalarSpec('wall_dev', ('wall',), kf=2., wall_lo=1.)])
    specs.append(conventional_heating(len(y)))
    return specs, control


def sweep_specifications(g, re, wavenumbers):
    """The prescribed profiles m = 1 and 6 and the heated wall at several wavenumbers."""
    grid = g.build(); y = grid['yc']; basis = basis_profiles(y)
    specs = [ScalarSpec('ref1_6', ('m1', 'm6'))]; control = {'ref1_6': basis[0] + 1j * basis[5]}
    for m in (1, 6):
        for kh in wavenumbers:
            name = f'dev{m}_{tag_of(kh)}'; specs.append(ScalarSpec(name, (f'm{m}',), kf=kh)); control[name] = basis[m - 1]
    specs.append(ScalarSpec('wall_ref', ('wall',), wall_lo=1.))
    for kh in wavenumbers:
        specs.append(ScalarSpec(f'wall_dev_{tag_of(kh)}', ('wall',), kf=kh, wall_lo=1.))
    specs.append(conventional_heating(len(y)))
    return specs, control


def wavenumber_sweep_specifications(g, re):
    return sweep_specifications(g, re, (0.5, 1., 2., 4.))


def short_box_specifications(g, re):
    """Check of the box and of waves longer than the box. Meant for a box 2 pi x pi, where kh = 1 and 2 are periodic
    in the box and kh = 0.5 is carried as an envelope; the same three wavenumbers are box-periodic in the
    4 pi x 2 pi box of the wavenumber sweep, so the difference at kh = 1, 2 measures the effect of the box and the
    difference at kh = 0.5 the effect of the box plus that of the envelope treatment."""
    return sweep_specifications(g, re, (0.5, 1., 2.))


def wall_wavenumbers_specifications(g, re, nmax):
    """The heated wall at kh = 0.5 n, n = 1 ... nmax, with its uniform member."""
    grid = g.build(); y = grid['yc']; basis = basis_profiles(y)
    specs = [ScalarSpec('ref1_6', ('m1', 'm6'))]; control = {'ref1_6': basis[0] + 1j * basis[5]}
    for n in range(1, nmax + 1):
        specs.append(ScalarSpec(f'wall_k{n}', ('wall',), kf=0.5 * n, wall_lo=1.))
    specs.append(ScalarSpec('wall_ref', ('wall',), wall_lo=1.))
    specs.append(conventional_heating(len(y)))
    return specs, control


def long_waves_specifications(g, re):
    """All eight prescribed profiles at kh = 0.25 and kh = 1, where the advective and removal frequencies are
    comparable (kU/r about 0.5 and 2), the profile m = 1 and the heated wall at longer waves still, and a volumetric
    source modulated along the flow."""
    grid = g.build(); y = grid['yc']; basis = basis_profiles(y); specs, control = [], {}
    for j in range(4):
        name = f'ref{2 * j + 1}_{2 * j + 2}'; specs.append(ScalarSpec(name, (f'm{2 * j + 1}', f'm{2 * j + 2}')))
        control[name] = basis[2 * j] + 1j * basis[2 * j + 1]
    for kh in (0.25, 1.):
        for j in range(8):
            name = f'dev{j + 1}_{tag_of(kh)}'; specs.append(ScalarSpec(name, (f'm{j + 1}',), kf=kh)); control[name] = basis[j]
    for kh in (0.0625, 0.125, 0.75):
        name = f'dev1_{tag_of(kh)}'; specs.append(ScalarSpec(name, ('m1',), kf=kh)); control[name] = basis[0]
    for kh in (0.25, 1., 2.):
        specs.append(ScalarSpec(f'src_{tag_of(kh)}', ('src',), kf=kh, src_y=np.ones(len(y), dtype=np.complex128),
                                note='uniform volumetric source modulated as Re{exp(ikx)}, both walls at zero, mean free'))
    specs.append(ScalarSpec('wall_ref', ('wall',), wall_lo=1.))
    for kh in (0.0625, 0.125, 0.25):
        specs.append(ScalarSpec(f'wall_dev_{tag_of(kh)}', ('wall',), kf=kh, wall_lo=1.))
    specs.append(conventional_heating(len(y)))
    return specs, control


def second_reynolds_specifications(g, re):
    """A set for a second Reynolds number. The wavenumbers were chosen for Re_tau = 395 in a box 2 pi x pi, so that
    k nu/u_tau spans the range of the Re_tau = 180 sets (0.0013 to 0.033); kh = 0.5 is then longer than the box and
    is carried as an envelope."""
    grid = g.build(); y = grid['yc']; basis = basis_profiles(y)
    specs = [ScalarSpec('ref1_2', ('m1', 'm2'))]; control = {'ref1_2': basis[0] + 1j * basis[1]}
    for kh in (0.5, 1., 2., 4.):
        name = f'dev1_{tag_of(kh)}'; specs.append(ScalarSpec(name, ('m1',), kf=kh)); control[name] = basis[0]
    specs.append(ScalarSpec('dev2_k4', ('m2',), kf=4.)); control['dev2_k4'] = basis[1]
    specs.append(ScalarSpec('wall_ref', ('wall',), wall_lo=1.))
    for kh in (0.5, 1., 2., 4., 9., 13.):
        specs.append(ScalarSpec(f'wall_dev_{tag_of(kh)}', ('wall',), kf=kh, wall_lo=1.))
    for kh in (2., 4.):
        specs.append(ScalarSpec(f'src_{tag_of(kh)}', ('src',), kf=kh, src_y=np.ones(len(y), dtype=np.complex128),
                                note='uniform volumetric source modulated as Re{exp(ikx)}, both walls at zero, mean free'))
    specs.append(conventional_heating(len(y)))
    return specs, control


SPECIFICATIONS = dict(pairs=pairs_specifications, wavenumber_sweep=wavenumber_sweep_specifications,
                      long_waves=long_waves_specifications, second_reynolds=second_reynolds_specifications,
                      short_box=short_box_specifications)
EXPERIMENTS = ('pairs', 'wavenumber_sweep', 'wall_wavenumbers', 'long_waves', 'second_reynolds', 'short_box')


# ---------------------------------------------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------------------------------------------
def dump(path, value):
    tmp = path.with_suffix('.tmp.json'); tmp.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n'); tmp.replace(path)


def sha256_of(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def wall_matrix(old, new, face=False):
    """Cubic-spline interpolation in y from one grid to another (zero value at both walls)."""
    src = old['yf'] if face else np.r_[-1., old['yc'], 1.]
    dst = new['yf'][1:-1] if face else new['yc']
    return CubicSpline(src, np.eye(len(src)), axis=0)(dst)[:, 1:-1]


def resize_field(field, oldgrid, s, face=False, lift=None):
    """Move a checkpoint field (kx, kz, y) to the grid of solver `s`: spline in y, exact truncation or zero padding
    of the Fourier modes in x and z. lift: wall values (lower, upper) of a scalar, removed before and restored
    after the interpolation."""
    old = oldgrid.build(); new = s.g.build(); a = field.to(s.device, dtype=torch.complex128)
    if lift is not None:
        lo, hi = lift; a = a.clone(); a[0, 0] -= torch.as_tensor(lo * (1 - old['yc']) / 2 + hi * (old['yc'] + 1) / 2, device=s.device) * (oldgrid.nx * oldgrid.nz)
    if oldgrid.ny != s.ny:
        mat = wall_matrix(old, new, face); a = a @ torch.as_tensor(mat.T, device=s.device, dtype=torch.complex128)
    if oldgrid.nx != s.nx or oldgrid.nz != s.nz:
        def indices(oldn, newn):
            oldfreq = np.rint(np.fft.fftfreq(oldn) * oldn).astype(int)
            newfreq = np.rint(np.fft.fftfreq(newn) * newn).astype(int)
            mapping = {int(k): i for i, k in enumerate(newfreq)}
            oldi = [i for i, k in enumerate(oldfreq) if int(k) in mapping]
            newi = [mapping[int(oldfreq[i])] for i in oldi]
            return (torch.as_tensor(v, device=s.device, dtype=torch.long) for v in (oldi, newi))
        oldx, newx = indices(oldgrid.nx, s.nx); oldz, newz = indices(oldgrid.nz, s.nz)
        b = torch.zeros((s.nx, s.nz, a.shape[-1]), device=s.device, dtype=torch.complex128)
        b[newx[:, None], newz[None, :]] = a[oldx[:, None], oldz[None, :]] * (s.nxz / (oldgrid.nx * oldgrid.nz)); a = b
    if lift is not None:
        a[0, 0] += torch.as_tensor(lo * (1 - new['yc']) / 2 + hi * (new['yc'] + 1) / 2, device=s.device) * s.nxz
    return a.to(s.cdt)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--experiment', choices=EXPERIMENTS, required=True)
    p.add_argument('--seed', type=int, required=True, help='seed of the initial perturbation of a new velocity realization')
    p.add_argument('--mode', choices=['short', 'production'], required=True)
    p.add_argument('--precision', choices=['single', 'double'], default='single', help='precision of the time advancement')
    p.add_argument('--tag', required=True, help='name of the run; its files go to <output-dir>/<tag>')
    p.add_argument('--output-dir', default='runs')
    p.add_argument('--device', default='cuda', help="'cuda' (default) or 'cpu' (small grids only)")
    p.add_argument('--threads', type=int, default=2, help='CPU threads')
    p.add_argument('--seconds', type=float, required=True, help='wall-clock limit of THIS job')
    p.add_argument('--save-margin', type=float, default=540., help='seconds kept before the limit for the state checkpoint')
    p.add_argument('--re', type=float, default=180., help='friction Reynolds number')
    p.add_argument('--nx', type=int, default=192); p.add_argument('--ny', type=int, default=216); p.add_argument('--nz', type=int, default=160)
    p.add_argument('--lx-over-pi', type=float, default=4.); p.add_argument('--lz-over-pi', type=float, default=2.)
    p.add_argument('--stretch', type=float, default=1.85, help='tanh stretching of the wall-normal grid')
    p.add_argument('--dt', type=float, default=.001)
    p.add_argument('--sample-interval', type=float, default=.1, help='time between samples, in h/u_tau')
    p.add_argument('--block-samples', type=int, default=50)
    p.add_argument('--nmax', type=int, default=12, help='wall_wavenumbers: harmonics n = 1 ... nmax of kh = 0.5')
    p.add_argument('--restart-from', default=None, help='fields.ckpt of a finished run: continue its velocity field')
    p.add_argument('--restart-sha', default=None, help='SHA-256 of that checkpoint')
    p.add_argument('--transfer-scalars', action='store_true', help='with --restart-from: take the scalar fields from it too')
    p.add_argument('--velocity-time', type=float, default=60.)
    p.add_argument('--scalar-time', type=float, default=40.)
    p.add_argument('--average-time', type=float, default=80.)
    args = p.parse_args()
    device = torch.device(args.device)
    on_gpu = device.type == 'cuda'
    if on_gpu and not torch.cuda.is_available():
        raise RuntimeError('CUDA is not available; --device cpu runs small grids')
    if args.transfer_scalars and args.restart_from is None:
        raise ValueError('--transfer-scalars needs --restart-from')
    torch.set_num_threads(args.threads); begin = time.monotonic()
    re = float(args.re); continuation = args.restart_from is not None
    out = Path(args.output_dir) / args.tag; out.mkdir(parents=True, exist_ok=True)
    state_path = out / 'state.ckpt'; field_path = out / 'fields.ckpt'
    g = Grid(args.nx, args.ny, args.nz, args.lx_over_pi * np.pi, args.lz_over_pi * np.pi, args.stretch)
    if args.experiment == 'wall_wavenumbers':
        specs, control = wall_wavenumbers_specifications(g, re, args.nmax)
    else:
        specs, control = SPECIFICATIONS[args.experiment](g, re)
    short = args.mode == 'short'
    dt = args.dt
    n_vel = 0 if continuation else (20 if short else round(args.velocity_time / dt))
    n_scalar = 30 if short else round(args.scalar_time / dt)
    n_avg = 10 if short else round(args.average_time / dt)
    interval = 5 if short else max(1, round(args.sample_interval / dt))
    block_samples = 2 if short else args.block_samples
    hashes = {Path(f).name: hashlib.sha256((HERE / f).read_bytes()).hexdigest() for f in SOURCES}

    # ---------------- state ----------------
    if state_path.exists() and not short:
        st = torch.load(state_path, map_location='cpu', weights_only=False)
        result = json.loads((out / 'result.json').read_text())
        result.setdefault('resumes', []).append(dict(at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                                                     phase=st['phase'], step=st['n']))
        phase, n = st['phase'], st['n']
        print('RESUME', json.dumps(dict(phase=phase, step=n, t=st['t'])), flush=True)
    else:
        st = None
        phase, n = ('scalar' if continuation else 'velocity'), 0
        config = dict(vars(args))
        for key in ('output_dir', 'restart_from'):             # names only: no local paths in the record
            if config[key] is not None:
                config[key] = Path(config[key]).name
        result = dict(run_complete=False, started_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                      config=config, grid=dict(nx=g.nx, ny=g.ny, nz=g.nz, lx=g.lx, lz=g.lz, stretch=g.stretch),
                      Re_tau=re, Pr=PR, precision=args.precision,
                      velocity_field=('continued from the final checkpoint of an earlier run' if continuation
                                      else 'new realization'),
                      new_velocity_seeds=[] if (continuation or short) else [args.seed],
                      sampling_interval=interval * dt, block_time=interval * dt * block_samples,
                      specs=[s.describe() for s in specs], wavenumbers=sorted({float(s.kf) for s in specs}),
                      monitor=[], samples=0, blocks=0, hashes=hashes, resumes=[])
    dump(out / 'result.json', result)

    def elapsed():
        return time.monotonic() - begin

    def deadline_near():
        return elapsed() > args.seconds - args.save_margin

    def synchronize():
        if on_gpu:
            torch.cuda.synchronize()

    def release():
        gc.collect()
        if on_gpu:
            torch.cuda.empty_cache()

    def monitor(s, ph, step, t):
        um = s.u[0, 0].real / s.nxz
        info = dict(phase=ph, step=step, t=t, Ub=s.bulk_velocity(), CFL=s.cfl(), divergence=s.divergence_norm(),
                    wall_shear_lower=float(s.nu * um[0] / s.hf[0]), wall_shear_upper=float(s.nu * um[-1] / s.hf[-1]),
                    elapsed_seconds=elapsed())
        if not np.isfinite(info['Ub']) or not 1 < info['Ub'] < 100 or info['CFL'] > 3.:
            raise RuntimeError(f'the velocity field is not admissible: {info}')
        if hasattr(s, 'control'):
            info['maximum_scalar_mean'] = max(float(abs(s.phi[k][0, 0] / s.nxz).max()) for k in s.scalar_keys)
        result['monitor'].append(info); dump(out / 'result.json', result); print('MONITOR', json.dumps(info), flush=True)

    def save_state(s, ph, step, t, acc=None):
        d = dict(u=s.u, v=s.v, w=s.w, Nu_o=s.Nu_o, Nv_o=s.Nv_o, Nw_o=s.Nw_o, phase=ph, n=step, t=t,
                 gamma=s.gamma, ub=s.ub, precision=s.precision, seed=args.seed, grid=result['grid'], dt=s.dt)
        if hasattr(s, 'phi') and s.scalar_keys:
            d['phi'] = s.phi; d['Nphi_o'] = s.Nphi_o
        if acc is not None:
            d['acc'] = acc
        tmp = state_path.with_suffix('.tmp'); torch.save(d, tmp); tmp.replace(state_path)
        result['state_checkpoint'] = dict(phase=ph, step=step, t=t, saved_at=datetime.datetime.now(datetime.timezone.utc).isoformat())
        dump(out / 'result.json', result); print('STATE_SAVED', json.dumps(dict(phase=ph, step=step, t=t, elapsed=elapsed())), flush=True)

    def field_checkpoint(s, ph, t):
        tmp = field_path.with_suffix('.tmp')
        torch.save(dict(u=s.u, v=s.v, w=s.w, phi=s.phi, Nu_o=s.Nu_o, Nv_o=s.Nv_o, Nw_o=s.Nw_o, Nphi_o=s.Nphi_o,
                        phase=ph, t=t, grid=result['grid'], seed=args.seed, dt=s.dt, precision=s.precision,
                        gamma=s.gamma, ub=s.ub, Re_tau=re), tmp); tmp.replace(field_path)
        result['checkpoint'] = field_path.name; dump(out / 'result.json', result)

    def initialize_scalars(s):
        for key, val in control.items():
            s.phi[key][0, 0] = torch.as_tensor(val, device=device, dtype=s.cdt) * s.nxz
        for key in s.scalar_keys:
            if key.startswith('wall_'):
                s.phi[key][0, 0] = ((1 - s.yc) / 2).to(s.cdt) * s.nxz

    try:
        # ---------------- velocity phase (new realizations only) ----------------
        vsteps = []
        if phase == 'velocity':
            vel = MultiScalarChannelDNS(g, re, dt, PR, [], device=device, precision=args.precision, seed=args.seed)
            if st is None:
                vel.init_turbulent(); vel.refresh_gamma()
            else:
                for k in ['u', 'v', 'w', 'Nu_o', 'Nv_o', 'Nw_o']:
                    setattr(vel, k, st[k].to(device))
                vel.gamma, vel.ub = st['gamma'], st['ub']; st = None
            while n < n_vel:
                tick = time.monotonic(); vel.step(prime=(n == 0))
                if short:
                    synchronize(); vsteps.append(time.monotonic() - tick)
                n += 1
                if n % 50 == 0:
                    vel.refresh_gamma()
                if n % 2000 == 0:
                    monitor(vel, 'velocity_development', n, n * dt)
                if not short and deadline_near() and n < n_vel:
                    save_state(vel, 'velocity', n, n * dt); print('RESUMABLE_EXIT', flush=True); return
            state = {k: getattr(vel, k) for k in ['u', 'v', 'w', 'Nu_o', 'Nv_o', 'Nw_o']}
            del vel; release()
            s = ControlledScalarDNS(g, re, dt, PR, specs, device=device, precision=args.precision, seed=args.seed)
            for k, v in state.items():
                setattr(s, k, v)
            del state
            s.set_control(control); initialize_scalars(s)
            s.refresh_gamma(); phase, n = 'scalar', 0; t0 = args.velocity_time
            if not short:
                save_state(s, 'scalar', 0, t0)
        else:
            s = ControlledScalarDNS(g, re, dt, PR, specs, device=device, precision=args.precision, seed=args.seed)
            s.set_control(control)
            t0 = 0. if continuation else args.velocity_time
            if st is not None:
                for k in ['u', 'v', 'w', 'Nu_o', 'Nv_o', 'Nw_o']:
                    setattr(s, k, st[k].to(device))
                for key in s.scalar_keys:
                    s.phi[key] = st['phi'][key].to(device); s.Nphi_o[key] = st['Nphi_o'][key].to(device)
                s.gamma, s.ub = st['gamma'], st['ub']; acc = st.get('acc'); st = None
            else:
                # fresh continuation from the final checkpoint of an earlier run
                if not continuation:
                    raise RuntimeError('a new realization cannot start in the scalar phase without a state checkpoint')
                if args.restart_sha is None:
                    raise ValueError('a continuation needs --restart-from and --restart-sha')
                path = Path(args.restart_from)
                if sha256_of(path) != args.restart_sha:
                    raise ValueError('restart checksum mismatch')
                ck = torch.load(path, map_location='cpu', weights_only=False)
                if ck['phase'] != 'terminal':
                    raise ValueError('the restart file is not the final checkpoint of a finished run')
                if float(ck.get('Re_tau', 180.)) != re:
                    raise ValueError('restart checkpoint belongs to another Reynolds number')
                result['continuation_of_seed'] = int(ck['seed']); result['restart_time'] = float(ck['t'])
                oldgrid = Grid(**ck['grid'])
                if abs(oldgrid.lx - g.lx) > 1e-12 or abs(oldgrid.lz - g.lz) > 1e-12:
                    raise ValueError('restart checkpoint belongs to another box')
                s.u = resize_field(ck['u'], oldgrid, s); s.w = resize_field(ck['w'], oldgrid, s)
                s.v = resize_field(ck['v'], oldgrid, s, True)
                if args.transfer_scalars:
                    missing = [spec.name for spec in specs if spec.name not in ck['phi']]
                    if missing:
                        raise ValueError(f'the restart checkpoint does not carry the scalars {missing}')
                    for spec in specs:
                        s.phi[spec.name] = resize_field(ck['phi'][spec.name], oldgrid, s, lift=(complex(spec.wall_lo), complex(spec.wall_hi)))
                    for key, mean in s.control.items():
                        s.phi[key][0, 0] = mean * s.nxz
                del ck
                div = 1j * s.KX * s.u + 1j * s.KZ * s.w + s.dy_f2c(s.v); div[0, 0, 0] = 0
                pr = thomas_solve(s.pois, div); s.u -= 1j * s.KX * pr; s.w -= 1j * s.KZ * pr; s.v -= s.dy_c2f(pr)
                del div, pr
                if not args.transfer_scalars:
                    initialize_scalars(s)
                s.refresh_gamma(); acc = None
            release()
        # ---------------- development of the scalars ----------------
        steps = []
        if phase == 'scalar':
            while n < n_scalar:
                tick = time.monotonic(); s.step(prime=(n == 0))
                if short:
                    synchronize(); steps.append(time.monotonic() - tick)
                n += 1
                if n % 50 == 0:
                    s.refresh_gamma()
                if n % 2000 == 0:
                    monitor(s, 'scalar_development', n, t0 + n * dt)
                s.controller_records.clear()
                if not short and deadline_near() and n < n_scalar:
                    save_state(s, 'scalar', n, t0 + n * dt); print('RESUMABLE_EXIT', flush=True); return
            phase, n = 'averaging', 0; acc = None
            if not short:
                field_checkpoint(s, 'start_averaging', t0 + args.scalar_time)
                save_state(s, 'averaging', 0, t0 + args.scalar_time)
        # ---------------- averaging ----------------
        t1 = t0 + args.scalar_time
        observer = MomentObserver(s, specs, keep_factors=short)
        y = observer.s.yc.cpu().numpy(); hc = observer.s.hc.cpu().numpy()
        idx = np.array([np.argmin(abs((y + 1) * re - q)) for q in [5, 10, 15, 20, 30, 45, 60]])
        if acc is None:
            acc = dict(sample_times=[], sums={}, blocks=[], block={}, block_n=0, taps={}, sample_seconds=[], diag=[])

        def flush():
            if not acc['sample_times']:
                return
            arrays = dict(y=y, hc=hc, times=np.array(acc['sample_times']), tap_indices=idx)
            for key, val in acc['sums'].items():
                arrays['mean__' + key] = val / len(acc['sample_times'])
            for key in acc['sums']:
                arrays['block__' + key] = (np.stack([b[key] for b in acc['blocks']]) if acc['blocks']
                                           else np.zeros((0,) + acc['sums'][key].shape, dtype=acc['sums'][key].dtype))
            for key, val in acc['taps'].items():
                arrays['tap__' + key] = np.stack(val)
            arrays['block_counts'] = np.full(len(acc['blocks']), block_samples)
            tmp = out / 'raw_moments.tmp.npz'
            np.savez_compressed(tmp, **arrays); tmp.replace(out / 'raw_moments.npz')
            result.update(samples=len(acc['sample_times']), blocks=len(acc['blocks']), last_sampling_time=acc['sample_times'][-1])
            dump(out / 'result.json', result)

        while n < n_avg:
            s.step()
            if n % 50 == 0:
                s.refresh_gamma()
            if n % interval == 0:
                tick = time.monotonic(); raw, d = observer.sample(s)
                acc['sample_seconds'].append(time.monotonic() - tick); acc['diag'].append(d); acc['sample_times'].append((n + 1) * dt)
                for key, m in raw.items():
                    for name, v in m.items():
                        if not np.isfinite(v).all():
                            raise FloatingPointError(key + '/' + name)
                        q = key + '__' + name
                        if q not in acc['sums']:
                            acc['sums'][q] = np.zeros_like(v); acc['block'][q] = np.zeros_like(v)
                        acc['sums'][q] += v; acc['block'][q] += v
                    b = heat_flux_budget(m, s.sc[key]['spec'].kf, lambda a: np.gradient(a, y, axis=-1, edge_order=2), s.nu, s.alpha)
                    trace = dict(q=b['q'], p_s=b['p_s'], Pi_w=b['pressure']['w']['Pi'], force_w=b['pressure']['w']['force'],
                                 epsilon=b['epsilon'], residual=b['budget_residual'])
                    for name, v in trace.items():
                        acc['taps'].setdefault(key + '__' + name, []).append(v[..., idx])
                acc['block_n'] += 1
                if acc['block_n'] == block_samples:
                    acc['blocks'].append({k: v / acc['block_n'] for k, v in acc['block'].items()})
                    acc['block'] = {k: np.zeros_like(v) for k, v in acc['block'].items()}; acc['block_n'] = 0; flush()
                    if not short:
                        save_state(s, 'averaging', n + 1, t1 + (n + 1) * dt, acc)
                del raw
            s.controller_records.clear()
            n += 1
            if n % 2000 == 0:
                monitor(s, 'averaging', n, t1 + n * dt)
            if not short and deadline_near() and n < n_avg:
                flush(); save_state(s, 'averaging', n, t1 + n * dt, acc); print('RESUMABLE_EXIT', flush=True); return
        flush()
        if short:
            monitor(s, 'end_of_short_run', n, t1 + n * dt)
        if not short:
            field_checkpoint(s, 'terminal', t1 + args.average_time)
        result.update(run_complete=True, elapsed_seconds=elapsed(), ended_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                      sampling_seconds=acc['sample_seconds'],
                      pressure_identity_max=max(d['pressure_identity'] for d in acc['diag']),
                      observer_divergence_max=max(d['observer_divergence'] for d in acc['diag']),
                      evolution_divergence_max=max(d['evolution_divergence'] for d in acc['diag']),
                      CFL_max=max(d['CFL'] for d in acc['diag']),
                      peak_GiB=torch.cuda.max_memory_allocated() / 2 ** 30 if on_gpu else None,
                      median_velocity_step_seconds=float(np.median(vsteps)) if vsteps else None,
                      median_scalar_step_seconds=float(np.median(steps)) if steps else None,
                      median_sample_seconds=float(np.median(acc['sample_seconds'])) if acc['sample_seconds'] else None)
        dump(out / 'result.json', result)
        if state_path.exists() and not short:
            state_path.unlink()
        print('RUN_COMPLETE', json.dumps({k: result[k] for k in ['run_complete', 'elapsed_seconds', 'samples', 'blocks', 'peak_GiB',
                                                                'median_velocity_step_seconds', 'median_scalar_step_seconds', 'median_sample_seconds', 'CFL_max']}), flush=True)
    except Exception as exc:
        result.update(fault=repr(exc), elapsed_seconds=elapsed())
        dump(out / 'result.json', result); print(traceback.format_exc(), flush=True); raise


if __name__ == '__main__':
    main()
