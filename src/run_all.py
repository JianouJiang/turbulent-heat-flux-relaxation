#!/usr/bin/env python3
"""Run every analysis, the number writer, the tables and the figures in dependency order.

    python3 src/run_all.py --list                  # the steps and what each writes
    python3 src/run_all.py                         # everything (about an hour on a 10-core workstation)
    python3 src/run_all.py --from numbers          # from a step on (--to: up to a step)
    python3 src/run_all.py --only fig07_closures   # one step

Each step is one command of REPRODUCING.md; a step stops the run if it fails. The data must be in place first:
`python3 -I data/fetch_public_data.py`, `python3 -I data/fetch_dns_moments.py` and `python3 src/block_subset.py --all`
(REPRODUCING.md, steps 1-3). The parse stages of the third-party files are run in isolated mode (`-I`).
"""
import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SECOND = ('re_tau_395', 're_tau_395_blocks_1_16')
RUNS = ('long_waves',) + SECOND

# (name, command, what it writes); commands are run from the repository root
STEPS = [
    ('parse_databases', ['-I', 'src/public_databases.py'], 'reference_data/databases_cache.npz'),
    ('parse_kasagi', ['-I', 'src/kasagi_database.py', '--parse'], 'reference_data/kasagi_cache.npz'),
    ('stress_budget_similarity', ['src/stress_budget_similarity.py'], 'results/stress_budget_similarity.*'),
    ('rate_laws_and_prediction', ['src/rate_laws_and_prediction.py'], 'results/rate_laws_and_prediction.*'),
    ('conventional_rate', ['src/conventional_rate.py'], 'results/conventional_rate.*'),
    ('closure_classes', ['src/closure_classes.py'], 'results/closure_classes.*, results/closure_classes_extended.*'),
    ('calibration_identifiability', ['src/calibration_identifiability.py'], 'results/calibration_identifiability.*'),
    ('wall_heat_flux', ['src/wall_heat_flux.py'], 'results/wall_heat_flux*'),
    ('removal_relaxation', ['src/removal_relaxation.py'], 'results/removal_relaxation.*'),
    ('lag_decomposition', ['src/lag_decomposition.py'], 'results/lag_decomposition.*'),
    ('lag_two_term_closure', ['src/lag_two_term_closure.py'], 'results/lag_two_term_closure.json'),
    ('signed_balance', ['src/signed_balance.py'], 'results/signed_balance.*'),
    ('response_profiles', ['src/response_profiles.py'], 'results/response_profiles.*'),
    ('kasagi_database', ['src/kasagi_database.py'], 'results/kasagi_database.*'),
    ('short_run_validation', ['src/short_run_validation.py'], 'results/short_run_validation.*'),
] + [(f'validation_{r}', ['src/re_tau_395_validation.py', r, s], f'results/validation_{r}.*') for r, s in (
    ('re_tau_395', '12'), ('re_tau_395_blocks_1_16', '12'), ('re_tau_395_blocks_17_32', '48'),
    ('re_tau_395_blocks_17_24', '48'), ('re_tau_395_blocks_25_32', '66'), ('re_tau_395_blocks_25_28', '66'),
    ('re_tau_395_blocks_29_32', '75'))] + [
    ('late_stationarity', ['src/late_stationarity.py'], 'results/late_stationarity_re_tau_395.json'),
    ('fig02_data', ['src/figures/fig02_data.py'], 'results/fig02_validation_profiles.*'),
    ('parse_budget_tables', ['-I', 'src/database_budget_closure.py', '--parse'], 'reference_data/budget_tables_cache.npz'),
    ('database_budget_closure', ['src/database_budget_closure.py'], 'results/database_budget_closure.*'),
    ('rate_spreads', ['src/rate_spreads.py'], 'results/rate_spreads.*'),
    ('own_dissipation_rates', ['src/own_dissipation_rates.py'], 'results/own_dissipation_rates.*'),
] + [(f'prediction_scores_{r}', ['src/prediction_scores.py', r], f'results/prediction_scores_{r}.*') for r in RUNS] + [
    ('prediction_statements', ['src/prediction_statements.py'], 'results/prediction_statements_*'),
    ('long_run_profiles', ['src/long_run_profiles.py'] + list(RUNS), 'results/long_run_profiles_*'),
    ('response_profile_checks', ['src/response_profile_checks.py'], 'results/response_profile_checks.*'),
    ('calibration_long_waves', ['src/calibration_long_waves.py'], 'results/calibration_long_waves.*'),
    ('quadratic_form', ['src/quadratic_form.py'], 'results/quadratic_form.*'),
    ('quadratic_form_closure_classes', ['src/quadratic_form_closure_classes.py'], 'results/quadratic_form_closure_classes.*'),
    ('prediction_baselines', ['src/prediction_baselines.py'], 'results/prediction_baselines.*'),
    ('wall_flux_phase', ['src/wall_flux_phase.py'], 'results/wall_flux_phase.*'),
    ('partner_rate_checks', ['src/partner_rate_checks.py'], 'results/partner_rate_checks.json'),
    ('closure_input_checks', ['src/closure_input_checks.py'], 'results/closure_input_checks.json'),
    ('closure_constants_recipe', ['src/closure_constants_recipe.py'], 'results/closure_constants_recipe.json'),
    ('sign_and_ranking_checks', ['src/sign_and_ranking_checks.py'], 'results/sign_and_ranking_checks.json'),
    ('conventional_rate_checks', ['src/conventional_rate_checks.py'], 'results/conventional_rate_checks.json'),
    ('fig01_data', ['src/figures/fig01_data.py'], 'results/fig01_waveforms.*'),
    ('tab1_simulations', ['src/tables/tab1_simulations.py'], 'results/tab1_simulations.json, output/tables/tab1_simulations.tex'),
    ('design_values', ['src/design_values.py'], 'results/design_values.json'),
    ('text_constants', ['src/text_constants.py'], 'results/text_constants.json'),
    ('tab2_databases', ['src/tables/tab2_databases.py'], 'results/tab2_databases.json, output/tables/tab2_databases.tex'),
    ('tab3_response', ['src/tables/tab3_response.py'], 'results/tab3_response.json, output/tables/tab3_response.tex'),
    ('tab4_closures', ['src/tables/tab4_closures.py'], 'results/tab4_closures.json, output/tables/tab4_closures.tex, output/tables/tab_closuredefs.tex'),
    ('removal_time_scales', ['src/removal_time_scales.py'], 'results/removal_time_scales.json'),
    ('wavelength_comparison', ['src/wavelength_comparison.py'], 'results/wavelength_comparison.*'),
    ('closure_regression', ['src/closure_regression.py'], 'results/closure_regression.json'),
    ('calibration_sensitivity', ['src/calibration_sensitivity.py'], 'results/calibration_sensitivity.*'),
    ('published_closures', ['src/published_closures.py'], 'results/published_closures.*'),
    ('solver_verification', ['src/solver_verification.py'], 'results/solver_verification.*'),
    ('target_profile_errors', ['src/target_profile_errors.py'], 'results/target_profile_errors.*'),
    ('rate_imbalance', ['src/figures/rate_imbalance.py'], 'results/rate_imbalance.json'),
    ('supplement_tables', ['src/tables/supplement_tables.py'], 'results/supplement_tables.json, output/tables/supp_*.tex'),
    ('engineering_inputs', ['src/engineering_inputs.py'], 'results/engineering_inputs.json'),
    ('numbers', ['src/numbers/write_numbers.py'], 'results/numbers.json, results/numbers.tex'),
    ('equation_replay', ['src/equation_replay.py'], 'results/equation_replay.json'),
    ('calibration_validation', ['src/calibration_validation.py'], 'results/calibration_validation.json'),
    ('reconstruction_checks', ['src/reconstruction_checks.py'], 'results/reconstruction_checks.json'),
] + [(f'fig{n:02d}_{name}', [f'src/figures/fig{n:02d}_{name}.py'], f'output/figures/fig{n:02d}_{name}.pdf') for n, name in (
    (1, 'overview'), (2, 'validation'), (3, 'rates'), (4, 'phases'), (5, 'response'), (6, 'second_re'),
    (7, 'closures'), (8, 'wall_heat_flux'), (9, 'calibration'), (10, 'higher_re'))] + [
    ('check_figures', ['src/figures/check_figures.py'], 'output/figures/figure_checks.{json,md}')]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--list', action='store_true')
    ap.add_argument('--from', dest='start')
    ap.add_argument('--to', dest='stop', help='last step to run')
    ap.add_argument('--only')
    a = ap.parse_args()
    names = [s[0] for s in STEPS]
    if a.list:
        for name, cmd, out in STEPS:
            print(f'{name:34s} python3 {" ".join(cmd):60s} -> {out}')
        return
    steps = STEPS
    if a.only:
        steps = [s for s in STEPS if s[0] == a.only]
    else:
        first = names.index(a.start) if a.start else 0
        last = names.index(a.stop) if a.stop else len(STEPS) - 1
        steps = STEPS[first:last + 1]
    if not steps:
        sys.exit(f'no such step; --list shows them')
    log = Path(os.environ.get('HEATFLUX_OUTPUT', ROOT / 'output')) / 'run_all.log'     # times and peak memory
    env = dict(os.environ)
    env.setdefault('OMP_NUM_THREADS', '4')
    for name, cmd, out in steps:
        t0 = time.time()
        argv = [sys.executable] + cmd       # '-I' first: isolated mode (the scripts put src/ on the path themselves)
        print(f'== {name}: python3 {" ".join(cmd)}', flush=True)
        child = subprocess.Popen(argv, cwd=ROOT, env=env)
        _, status, usage = os.wait4(child.pid, 0)
        code = os.waitstatus_to_exitcode(status)
        line = (f'{name}: exit {code}, {time.time() - t0:.0f} s, peak memory {usage.ru_maxrss / 1024:.0f} MB -> {out}')
        print('   ' + line, flush=True)
        log.parent.mkdir(parents=True, exist_ok=True)
        with log.open('a') as f:
            f.write(line + '\n')
        if code != 0:
            sys.exit(f'step {name} failed')


if __name__ == '__main__':
    main()
