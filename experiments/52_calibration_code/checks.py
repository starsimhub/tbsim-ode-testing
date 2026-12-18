"""
Experiment 52, the build's checks: `tbode4.calib` reproduces experiment 51 exactly. From the repo root:

    PYTHONPATH=v4 v4/.venv/bin/python experiments/52_calibration_code/checks.py [n_arm3] [n_other]

Five checks, written to checks.out and checks.obj (the per-draw comparisons):

1. **Data files:** the four files `tbode4.calib` carries are byte-identical to the ones exps 35, 46 and 49 read.
2. **Parameters:** for each of exp 51's four arms, `calib.Space(arm)` names its parameters in the same order as exp 51's `Space`, and maps
   random points of the unit cube to the same parameter dicts.
3. **Targets:** the same 17 targets, and the same log-likelihood at saved points of exp 51's SMC runs.
4. **Draws:** at points taken from exp 51's SMC runs, spanning each status, `calib.score()` gives the same log-likelihood, targets, outputs,
   status, reasons and solves as exp 51's `score()` run here. Both are also compared with the values exp 51 saved, which were computed on
   Coiled: that difference is the platform's, not the code's.
5. **SMC:** `calib.smc_staged` is exp 49's function unchanged (source text), and two short `calib.run_smc()` runs give the same points as exp 51's
   `run_smc()` at the same seed and settings.

Check 5 writes a short test run into exp 51's folder (its `run_smc` writes beside itself); checks.py deletes those files afterwards.
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
os.environ.setdefault('EXP51_ARM', '3')
import sys
import shutil
import inspect
import hashlib
import importlib.util
import multiprocessing as mp
import numpy as np
import sciris as sc
import starsim as ss

here = sc.thispath(__file__)
root = here.parents[1]
sys.path.insert(0, str(root / 'v4'))
import tbode4 # noqa: E402
from tbode4 import calib # noqa: E402

e51 = root / 'experiments' / '51_previously_treated_pre1995'
arms = [0, 1, 2, 3]


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


r51 = load_module('run51', e51 / 'run.py')
r49, r46 = r51.r49, r51.r46
L = []


def say(msg=''):
    print(msg, flush=True)
    L.append(msg)


#%% 1. Data files

def check_data():
    say('1. Data files: the copies in tbode4/calib/data against the files exps 35, 46 and 49 read')
    pairs = [('outcome_schedule.csv', root / 'experiments' / '35_treatment_outcomes' / 'outcome_schedule.csv'),
             ('outcomes_all_new.csv', root / 'experiments' / '35_treatment_outcomes' / 'outcomes_all_new.csv'),
             ('notifications.csv', root / 'experiments' / '49_smc_v14' / 'data_notifications.csv'),
             ('demography_pop.obj', root / 'experiments' / '46_treatment_v14' / 'demography_pop.obj')]
    ok = True
    for name, src in pairs:
        dst = calib.model.datadir / name
        same = hashlib.sha256(dst.read_bytes()).hexdigest() == hashlib.sha256(src.read_bytes()).hexdigest()
        ok &= same
        say(f'   {name:<24} {"identical" if same else "DIFFERENT"} to {src.relative_to(root)}')
    say(f'   {"PASS" if ok else "FAIL"}')
    say()
    return ok


#%% 2. Parameters

def check_pars(n=5000, seed=52):
    say(f'2. Parameters: {n:,} random points of the unit cube per arm, through exp 51\'s Space and calib.Space')
    rng = np.random.default_rng(seed)
    ok = True
    for arm in arms:
        old, new = r51.Space(arm), calib.Space(arm)
        same_names = list(old.names) == list(new.names)
        worst, bad_keys, bad_flags = 0.0, set(), set()
        for z in rng.random((n, len(new.names))):
            a, b = old.from_unit(z), new.from_unit(z)
            bad_keys |= set(a) ^ set(b)
            for k in set(a) & set(b):
                if isinstance(a[k], (bool, str)):
                    if a[k] != b[k]:
                        bad_flags.add(k)
                else:
                    worst = max(worst, abs(float(a[k]) - float(b[k])))
        good = same_names and not bad_keys and not bad_flags and worst == 0
        ok &= good
        say(f'   arm {arm} ({len(new.names)} parameters): names {"same" if same_names else "DIFFERENT"}, keys '
            f'{"same" if not bad_keys else "DIFFERENT " + str(sorted(bad_keys))}, largest absolute difference {worst:.1e}'
            + (f', flags differ: {sorted(bad_flags)}' if bad_flags else ''))
    say(f'   {"PASS" if ok else "FAIL"}')
    say()
    return ok


#%% 3. Targets

def check_targets(n=5000, seed=52):
    say('3. Targets: the dict, each interval and centre, and the log-likelihood at saved points')
    ok = list(r51.targets) == list(calib.targets)
    say(f'   keys and order: {"same" if ok else "DIFFERENT"} ({len(calib.targets)} targets)')
    diffs = []
    for k in r51.targets:
        a, b = r51.targets[k], calib.targets[k]
        if set(a) != set(b) or any(a[kk] != b[kk] for kk in a):
            diffs.append(k)
        if np.any(np.atleast_1d(r46.interval(a)) != np.atleast_1d(calib.interval(b))):
            diffs.append(f'{k} (interval)')
        if r46.centre(a) != calib.centre(b):
            diffs.append(f'{k} (centre)')
    ok &= not diffs
    say(f'   values, intervals and centres: {"same" if not diffs else "DIFFERENT: " + str(diffs)}')
    R = sc.load(e51 / 'smc_arm3_seed1.obj')
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(R.points.outs), min(n, len(R.points.outs)), replace=False)
    worst = 0.0
    for i in idx:
        v = dict(zip(R.out_keys, R.points.outs[i]))
        a, b = r46.loglik(v, r51.targets), calib.loglik(v)
        if np.isfinite(a) != np.isfinite(b):
            worst = np.inf
        elif np.isfinite(a):
            worst = max(worst, abs(a - b))
    ok &= worst == 0
    say(f'   log-likelihood at {len(idx):,} saved points: largest absolute difference {worst:.1e}')
    say(f'   {"PASS" if ok else "FAIL"}')
    say()
    return ok


#%% 4. Draws

def sample_points(arm, n, seed=52):
    """ n points of an arm's SMC run, spread over its statuses: at least a few of each, the rest 'ok' """
    R = sc.load(e51 / f'smc_arm{arm}_seed1.obj')
    P = R.points
    rng = np.random.default_rng(seed + arm)
    take = {}
    rare = [s for s in np.unique(P.status) if s not in ['ok', 'outside']]
    per = max(2, n//10)
    for s in rare:
        idx = np.flatnonzero(P.status == s)
        take[s] = rng.choice(idx, min(per, len(idx)), replace=False)
    idx = np.flatnonzero(P.status == 'ok')
    take['ok'] = rng.choice(idx, min(n - sum(len(v) for v in take.values()), len(idx)), replace=False)
    order = np.concatenate([take[s] for s in sorted(take)])
    return R, order


def _pair(job):
    """ One point through exp 51's score() and calib's, in a worker """
    i, z = job
    ll_old, k_old = r51.score(z)
    ll_new, k_new = calib.score(z)
    return i, ll_old, k_old, ll_new, k_new


def check_draws(n3=200, n_other=60, ncpus=4):
    say(f'4. Draws: points from exp 51\'s SMC runs ({n3} for arm 3, {n_other} for arms 0-2), through exp 51\'s score() and calib.score()')
    ss.compile(verbose=False)
    calib.model.population_by_age()
    r46.population_by_age()
    out = {}
    allok = True
    for arm in arms:
        R, order = sample_points(arm, n3 if arm == 3 else n_other)
        P = R.points
        r51.space = r51.Space(arm) # Exp 51's score() reads its module global
        calib.set_arm(arm)
        with mp.get_context('fork').Pool(ncpus, maxtasksperchild=1) as pool:
            res = sorted(pool.map(_pair, [(int(i), P.z[i]) for i in order], chunksize=1))
        rows = []
        for i, ll_old, k_old, ll_new, k_new in res:
            sav = P.outs[i]
            rel = lambda a, b: float(np.nanmax(np.abs(np.asarray(a) - np.asarray(b))/np.where(np.abs(b) > 0, np.abs(b), 1.0))) if np.isfinite(b).any() else 0.0
            dll = lambda a, b: 0.0 if (not np.isfinite(a) and not np.isfinite(b)) else abs(a - b)
            rows.append(dict(i=i, status_saved=P.status[i], status_new=k_new['status'], same_status=k_new['status'] == P.status[i] == k_old['status'],
                             same_reasons=k_new['reasons'] == P.reasons[i] == k_old['reasons'], ll_saved=P.loglik[i], ll_old=ll_old, ll_new=ll_new,
                             d_ll_code=dll(ll_new, ll_old), d_ll_saved=dll(ll_new, P.loglik[i]), d_outs_code=rel(k_new['values'], k_old['values']),
                             d_outs_saved=rel(k_new['values'], sav), d_rule=rel(k_new['rule'], k_old['rule']), d_mu_f=rel(k_new['mu_f'], k_old['mu_f']),
                             same_reruns=int(k_new['reruns']) == int(k_old['reruns']) == int(P.reruns[i]), d_foi=dll(k_new['foi_h'], k_old['foi_h'])))
        out[arm] = rows
        g = lambda k: np.array([r[k] for r in rows], dtype=float)
        code = max(np.nanmax(g('d_ll_code')), np.nanmax(g('d_outs_code')), np.nanmax(g('d_rule')), np.nanmax(g('d_mu_f')), np.nanmax(g('d_foi')))
        same = all(r['same_status'] and r['same_reasons'] and r['same_reruns'] for r in rows)
        good = bool(same and code == 0)
        allok &= good
        counts = {s: sum(1 for r in rows if r['status_saved'] == s) for s in sorted({r['status_saved'] for r in rows})}
        say(f'   arm {arm}: {len(rows)} points {counts}')
        say(f'      calib against exp 51 here: status, reasons and reruns {"all the same" if same else "DIFFER"}; largest difference over log-likelihood, '
            f'targets, outputs, the deaths rule, mu_f and the force of infection {code:.1e}')
        say(f'      calib against the values exp 51 saved (run on Coiled): log-likelihood {np.nanmax(g("d_ll_saved")):.1e}, '
            f'targets and outputs (relative) {np.nanmax(g("d_outs_saved")):.1e}')
    say(f'   {"PASS" if allok else "FAIL"}')
    say()
    return allok, out


#%% 5. SMC

def check_smc_source():
    """ calib.smc_staged is exp 49's function unchanged: the source text, with the docstring left out """
    body = lambda f: ''.join(inspect.getsource(f).split('"""')[::2])
    same = body(calib.smc_staged) == body(r49.smc_staged)
    say(f'5a. smc_staged: source outside the docstring {"identical to exp 49\'s" if same else "DIFFERENT from exp 49\'s"}')
    return same


def one_smc_run(label, kw, seed=1, arm=3, ncpus=4):
    """ One short SMC run through exp 51's run_smc() and calib.run_smc(), at the same seed and settings """
    say(f'   {label}: arm {arm}, ' + ', '.join(f'{k} {v}' for k, v in kw.items()))
    tag = f'arm{arm}_seed{seed}_test'
    for folder in [e51, here]: # Start both from scratch, so neither resumes an earlier run
        shutil.rmtree(folder / 'checkpoints' / tag, ignore_errors=True)
        (folder / f'smc_{tag}.obj').unlink(missing_ok=True)
    os.environ['EXP51_NCPUS'] = str(ncpus)
    r51.ncpus = ncpus
    r51.space = r51.Space(arm)
    old = r51.run_smc(arm, seed, **kw)
    calib.set_arm(arm)
    new = calib.run_smc(here, tag, rand_seed=51000 + 1000*arm + seed, ncpus=ncpus, **kw)
    d_z = float(np.max(np.abs(old.z - new.z)))
    d_ll = float(np.nanmax(np.abs(np.where(np.isfinite(old.loglik), old.loglik, 0) - np.where(np.isfinite(new.loglik), new.loglik, 0))))
    same_inf = bool(np.all(np.isfinite(old.loglik) == np.isfinite(new.loglik)))
    d_ev = abs(old.log_evidence - new.log_evidence)
    same_runs = old.runs == new.runs and old.model_runs == new.model_runs and len(old.stages) == len(new.stages)
    same_pts = old.points.z.shape == new.points.z.shape and np.array_equal(old.points.z, new.points.z) and np.array_equal(old.points.status, new.points.status)
    good = d_z == 0 and d_ll == 0 and same_inf and d_ev == 0 and same_runs and same_pts
    say(f'      population: largest difference in the points {d_z:.1e}, in the log-likelihoods {d_ll:.1e} (the same points infinite: {same_inf})')
    say(f'      {old.runs} points and {old.model_runs} model runs over {len(old.stages)} stage{"s" if len(old.stages) != 1 else ""}, against {new.runs}, '
        f'{new.model_runs} and {len(new.stages)}; log evidence differs by {d_ev:.1e}; the {len(new.points.z):,} points kept are '
        f'{"the same" if same_pts else "DIFFERENT"}')
    say(f'      {"PASS" if good else "FAIL"}')
    for folder in [e51, here]: # Clean up the test run
        shutil.rmtree(folder / 'checkpoints' / tag, ignore_errors=True)
        (folder / f'smc_{tag}.obj').unlink(missing_ok=True)
        ck = folder / 'checkpoints'
        if ck.exists() and not any(ck.iterdir()):
            ck.rmdir()
    return good


def check_smc_run(ncpus=4):
    """
    Two short SMC runs through both versions: one at the production moves (`moved=0.9999`), which a cap on the points run ends inside its first
    stage, and one at faster moves, which runs several stages, so that the checkpoint written after each stage and the points collected from them
    are exercised too
    """
    say('5b. Short SMC runs through exp 51\'s run_smc() and calib.run_smc(), at the same seed and settings')
    ok = one_smc_run('production moves, one stage', dict(samples=60, max_runs=2000, moved=0.9999, max_moves=100), ncpus=ncpus)
    ok &= one_smc_run('faster moves, several stages', dict(samples=60, max_runs=1200, moved=0.9, max_moves=5), ncpus=ncpus)
    say(f'   {"PASS" if ok else "FAIL"}')
    say()
    return ok


#%% Everything

def main(n3=200, n_other=60):
    tbode4.save_versions(here, 'v4')
    say(f'Experiment 52, build checks: tbode4.calib against experiment 51, on {os.uname().nodename}')
    say(f'tbsim {tbode4.versions("v4")["tbsim"]}, starsim {tbode4.versions("v4")["starsim"]}')
    say()
    ok = [check_data(), check_pars(), check_targets()]
    drew, rows = check_draws(n3, n_other)
    ok.append(drew)
    ok.append(check_smc_source())
    ok.append(check_smc_run())
    sc.save(here / 'checks.obj', sc.objdict(draws=rows))
    say(f'All checks: {"PASS" if all(ok) else "FAIL"}')
    sc.savetext(here / 'checks.out', '\n'.join(L))


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 200, int(sys.argv[2]) if len(sys.argv) > 2 else 60)
