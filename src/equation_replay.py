"""Reconstruct the two printed transport equations and compare their solutions with the deposited DNS predictions."""
from pathlib import Path
import json
import re
import numpy as np
from scipy.sparse import bmat, csc_matrix, diags, eye
from scipy.sparse.linalg import spsolve

import channel_moments as C
import public_databases as DB
import prediction_baselines as B
import rate_laws_and_prediction as PRED
from conventional_rate import bounded
from closure_input_checks import fv_diffusion_matrix

ROOT = Path(__file__).resolve().parents[1]
EQUATION = ROOT/'closure/transport_equations.tex'
OUT = C.OUT/'equation_replay.json'
RTOL, ATOL = 1e-10, 1e-12  # published-array replay, same criteria as the calibration audit


def prescription(tex, numbers):
    section = tex
    eq, = [x for x in re.findall(r'\\begin\{equation\}(.*?)\\end\{equation\}',section,re.S)
           if r'\label{eq:two-rates}' in x]
    rows = re.sub(r'\s+', '', eq.split(r'\begin{aligned}')[1].split(r'\end{aligned}')[0]).split(r'\\')
    # Match the signs, left-hand component, gradient stresses and shear source.
    coefficients = {}
    terms = {'y':(r'\frac{R_{yy}}{\nu_t}',r"-R_{xy}\,ik\hatT-R_{yy}\hatT',"),
             'x':(r'\frac{\varepsilon}{R_{xx}}',r"-R_{xx}\,ik\hatT-R_{xy}\hatT'-Sq_y.")}
    for row,(i,(rate,production)) in zip(rows,terms.items(),strict=True):
        sigma,c = re.findall(r'\\(n[A-Z][A-Za-z]+)',row)
        expected = r'\mathcalL_{' + chr(92)+sigma+'}q_'+i+'+'+chr(92)+c+rate+'q_'+i+'&='+production
        assert row == expected, (i,row,expected)
        coefficients[i] = (float(numbers[c]), float(numbers[sigma]))
    return (*[coefficients[i][0] for i in ('x','y')], *[coefficients[i][1] for i in ('x','y')])


def measured_drive_checks():
    """Recompute Eq. (4), the gain in Table S8 and both phase weights in Fig. 5(b)."""
    run = C.Run(C.RUNS/'re_tau_395')
    fields = run.cases(keys=['F1_A', 'wall_dev_k13'])
    case = fields['wall_dev_k13']
    drive = C.drive(case, 0)
    gradient = 1j * case['k'] * case['T']
    np.testing.assert_allclose(case['G'][0], gradient, rtol=RTOL, atol=ATOL)
    np.testing.assert_allclose(drive, case['storage_advection'][0] - C.removal(case, 0), rtol=RTOL, atol=ATOL)
    w = run.band()
    mask = w > 0
    rate = bounded(run, fields['F1_A'], 0)[mask]
    amplitude = C.norm(w[mask], case['q'][0, mask])
    gain = amplitude / C.norm(w[mask], drive[mask] / rate)
    wrong_gain = amplitude / C.norm(w[mask], gradient[mask] / rate)
    saved = json.loads((C.OUT/'prediction_scores_re_tau_395.json').read_text())['cases']['wall_dev_k13']
    np.testing.assert_allclose(gain, saved['gain_x'], rtol=RTOL, atol=ATOL)
    assert not np.isclose(gain, wrong_gain, rtol=RTOL, atol=ATOL)
    cell = np.argmin(np.where(run.lower, abs(run.yp-15), np.inf))
    phase_archive = json.loads((C.OUT/'lag_decomposition.json').read_text())['kh2']
    phases = {}
    for name in C.MODULATED:
        phases[name] = {key: [] for key in ('shear_against_total_production', 'transport_part_shear_weight',
                                            'factor_shear_weight', 'transport_part_x', 'factor_x')}
    for _, realization in C.realizations():
        for name, f in realization.cases(keys=C.MODULATED).items():
            q, shear, production = f['q'][0], f['p_s'], C.production(f, 0)
            # Express the drive through the other side of the measured budget.
            measured = production + C.transport(f, 0) + f['F'][0] + f['budget_residual'][0]
            np.testing.assert_allclose(measured, C.drive(f, 0), rtol=RTOL, atol=ATOL)
            base = realization.band() * abs(q)
            for key, weight, left, right in (
                    ('shear_against_total_production', base*abs(shear), shear, production),
                    ('transport_part_shear_weight', base*abs(shear), production, measured),
                    ('factor_shear_weight', base*abs(shear), measured, q),
                    ('transport_part_x', base*abs(measured), production, measured),
                    ('factor_x', base*abs(measured), measured, q)):
                phases[name][key].append(C.mean_phase(weight, left, right))
    for name, terms in phases.items():
        for key, values in terms.items():
            summary = phase_archive[name][key]
            np.testing.assert_allclose([min(values), np.median(values), max(values)],
                                       [summary['min'], summary['median'], summary['max']], rtol=RTOL, atol=ATOL)
    def parts(z):
        return [float(z.real), float(z.imag)]
    return dict(y_plus=float(run.yp[cell]), drive_real_imag=parts(drive[cell]),
                gradient_real_imag=parts(gradient[cell]), gain=gain, gain_with_gradient=wrong_gain,
                phase_cases=len(phases), realizations=len(C.SEEDS), phase_medians_and_ranges=5*len(phases))


def solve_case(params, regular, floor):
    run = C.Run(C.RUNS/'re_tau_395')
    f = run.cases(keys=['wall_dev_k13','F1_A'])
    uniform = f['F1_A']
    eps,_ = C.epsilon_of(run,uniform)
    case=f['wall_dev_k13']
    k, R, U = (case[key] for key in ('k','R','U'))
    y,h=run.y,run.hc
    ident=eye(len(y),format='csc')
    grad=csc_matrix(C.gradient(np.eye(len(y)),y).T)
    shear=C.gradient(uniform['U'],y)
    nut=np.maximum(0.,-uniform['R'][0,1]*shear/(shear**2+regular))
    cx,cy,sx,sy=params
    adv=1j*k*U+run.alpha*k*k
    rx=cx*eps/np.maximum(uniform['R'][0,0],floor)
    ry=cy*uniform['R'][1,1]/np.maximum(nut,floor)
    mol=(run.nu+run.alpha)/2
    def flux_matrix(rate,sigma):
        return diags(adv+rate)-csc_matrix(fv_diffusion_matrix(y,h,nut/sigma+mol))
    mx,my=flux_matrix(rx,sx),flux_matrix(ry,sy)
    px=diags(1j*k*R[0,0])+diags(R[0,1])@grad
    py=diags(1j*k*R[0,1])+diags(R[1,1])@grad
    T=case['T']
    qy=spsolve(my,-py@T)
    qx=spsolve(mx,-px@T-shear*qy)
    mean=diags(adv)-csc_matrix(fv_diffusion_matrix(y,h,np.full_like(y,run.alpha)))
    system=bmat([[mean,grad,1j*k*ident],[py,my,None],[px,diags(shear),mx]],format='csc')
    rhs=np.zeros(3*len(y),complex)
    rhs[0]=run.alpha/((y[0]+1)*h[0])  # lower-wall temperature one, upper-wall zero
    solved_t,solved_y,solved_x=np.split(spsolve(system,rhs),3)
    return {'apriori':{'qx':qx,'qy':qy},'coupled':{'T':solved_t,'qx':solved_x,'qy':solved_y}}


def main():
    tex=EQUATION.read_text()
    reg=json.loads((C.OUT/'numbers.json').read_text())['entries']
    params=prescription(tex,{k:v['text'] for k,v in reg.items()})
    regular,floor=(reg[k]['value'] for k in ('nLcRegular','nModRateFloor'))
    computed=solve_case(params,regular,floor)
    result={'case':'re_tau_395 / wall_dev_k13','rtol':RTOL,'atol':ATOL,'coefficients':params,'profiles':{}}
    archived=np.load(C.RECORDED/'predictions_re_tau_395.npz')
    def target(branch,comp):
        return archived[f'{branch}|wall_dev_k13|REL-CONST|{comp}']
    def error(a,b):
        return float(np.linalg.norm(a-b)/np.linalg.norm(b))
    for branch,fields in computed.items():
        for comp,v in fields.items():
            truth=target(branch,comp)
            np.testing.assert_allclose(v,truth,rtol=RTOL,atol=ATOL)
            result['profiles'][branch+' '+comp]=dict(cells=len(v),max_abs=float(max(abs(v-truth))),relative_norm=error(v,truth))
    swap_tex = tex.replace(r'\mathcal L_{\nClSigmaY}',r'\mathcal L_{TEMP}').replace(
        r'\mathcal L_{\nClSigmaX}',r'\mathcal L_{\nClSigmaY}').replace(r'\mathcal L_{TEMP}',r'\mathcal L_{\nClSigmaX}')
    swapped = prescription(swap_tex, {k:v['text'] for k,v in reg.items()})
    wrong=solve_case(swapped,regular,floor)['apriori']
    result['negative_controls']={}
    for comp in ('qx','qy'):
        ref=target('apriori',comp)
        for name,got in [('solved temperature for supplied temperature',computed['coupled'][comp]),('exchanged transport coefficients',wrong[comp])]:
            assert not np.allclose(got,ref,rtol=RTOL,atol=ATOL)
            result['negative_controls'][name+' '+comp]=error(got,ref)
    try:
        prescription(tex.replace(r"\hat T'-Sq_y", r"\hat T'+Sq_y"),{k:v['text'] for k,v in reg.items()})
    except AssertionError:
        result['negative_controls']['reversed printed shear sign']='detected before solve'
    else: raise AssertionError('reversed shear accepted')
    result['measured_drive'] = measured_drive_checks()
    rows={}
    for name,d in DB.load_all().items():
        pred=B.predict_const(d,params[0],params[1],params[2:])
        scores=PRED.score(d,*pred)
        rows[name]={k:scores[k] for k in ('nusselt_error','qx_peak')}
    assert len(rows)==12
    result['uniform_by_target']=rows
    branch=json.loads((C.OUT/'prediction_baselines.json').read_text())['two_constant_rounding']['three_decimals']
    for k in ('nusselt_error','qx_peak'):
        values=[v[k] for v in rows.values()]
        extrema=[min(values),max(values)]
        np.testing.assert_allclose(extrema,branch[k+'_range'],atol=ATOL,rtol=RTOL)
        result[k+'_percent']=[100*z for z in extrema]
    OUT.write_text(json.dumps(result,indent=2)+'\n')
    print(OUT.name,json.dumps({k:v for k,v in result.items() if k!='uniform_by_target'},indent=1))

if __name__=='__main__':
    main()
