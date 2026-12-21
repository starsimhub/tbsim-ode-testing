"""
Exp 54: a mortality / prevalence target in place of Mort_to_Inc, and an exponential rather than linear fall in the untreated TB death rate.

    PYTHONPATH=v4:experiments/54_mortality_target_and_shape v4/.venv/bin/python experiments/54_mortality_target_and_shape/run.py coverage ARM [n]
    PYTHONPATH=v4:experiments/54_mortality_target_and_shape v4/.venv/bin/python experiments/54_mortality_target_and_shape/run.py smc ARM SEED [max_runs]

Stage 0's checks are in checks.py. Stage 1 (coverage) runs on the laptop; stage 2 (SMC) on Coiled, one run per VM.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import sciris as sc

import tbode4
import exp54
from tbode4 import calib

here = Path(__file__).resolve().parent
ncpus = int(os.environ.get('EXP54_NCPUS') or 4) # The laptop's limit; a Coiled VM sets its own


def flat_targets(tg=None):
    """ The targets as one row each: a Dirichlet becomes its Beta marginals, one per component """
    out = []
    for k, t in (tg if tg is not None else calib.targets_used()).items():
        if t['kind'] == 'dirichlet':
            out += list(calib.dirichlet_marginals(t).items())
        else:
            out.append((k, t))
    return out


#%% Stage 1: coverage check (laptop)

def coverage(arm, n=2000, seed=50):
    """ n prior draws of an arm (README, stage 1): each target's data interval against the prior predictive spread, and draws meeting every target.
    Arms 1 and 3 share a target set, as do arm 2 and exp 53's arm 2, so arms 1 and 2 cover all four cells """
    sp = exp54.set_up(arm).space
    rng = np.random.default_rng(54000 + seed + arm)
    Z = rng.random((n, len(sp.names)))
    jobs = [(i, sp.from_unit(Z[i]), {}) for i in range(n)]
    tbode4.save_versions(here, 'v4')
    res = calib.run_jobs(jobs, n=ncpus, log_every=250)
    keys = calib.smc.keys
    rows = []
    for q in res:
        t = calib.adjust(q.targets, q.x) if q.status == 'ok' else {}
        row = dict(i=q.i, status=q.status, reasons=q.reasons, loglik=calib.loglik(t) if q.status == 'ok' else -np.inf, secs=q.secs)
        row.update({k: t.get(k, np.nan) for k in keys})
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(here / f'coverage_arm{arm}.csv', index=False)
    sc.save(here / f'coverage_arm{arm}.obj', sc.objdict(z=Z, df=df, names=sp.names))
    ok = df[df.status == 'ok']
    flat = flat_targets()
    L = [f'Coverage check, arm {arm}: {n} prior draws; by status {df.status.value_counts().to_dict()}',
         f'  {"target":<22} {"data 95%":>19}  {"prior predictive 2.5-97.5%":>29}  {"share inside":>12}  inside the spread']
    inside_all = np.ones(len(ok), dtype=bool)
    fails = []
    for k, t in flat:
        lo, hi = calib.interval(t)
        hi = min(hi, t.get('max', np.inf))
        v = ok[k].to_numpy(dtype=float)
        ins = (v >= lo) & (v <= hi)
        inside_all &= ins
        plo, phi = np.nanquantile(v, [0.025, 0.975])
        covered, partly = plo <= lo and phi >= hi, phi >= lo and plo <= hi
        if not partly:
            fails.append(k)
        L.append(f'  {k:<22} {lo:>9.4f}-{hi:<9.4f}  {plo:>14.4f}-{phi:<14.4f}  {ins.mean():>11.1%}  {"yes" if covered else ("partly" if partly else "NO")}')
    L.append(f'  draws meeting all {len(flat)} targets at once: {int(inside_all.sum())} of {len(ok)} usable (for information; CONVENTIONS.md 8)')
    L.append(f'  {"PASS" if not fails else "FAIL"}' + (f': no draw in the interval of {fails}' if fails else '') + " (each target's own coverage)")
    text = '\n'.join(L)
    sc.savetext(here / f'coverage_arm{arm}.out', text)
    print(text)
    return not fails


#%% Stage 2: SMC (Coiled)

def tag_of(arm, seed, max_runs=None, samples=None):
    """ The name of one SMC run, which names its checkpoints and its result file; a short test run is marked """
    return f'arm{arm}_seed{seed}' + ('' if max_runs is None and samples in (None, 1000) else '_test')


def smc(arm, seed, max_runs=None, samples=None, store=None):
    """
    One SMC run of an arm, checkpointed after every stage and mirrored to blob storage (tbode4.calib.run_smc). On a Coiled VM the launcher sets
    EXP54_STORE (the store's root), EXP54_NCPUS and EXP54_SAMPLES
    """
    exp54.set_up(arm)
    samples = int(samples or os.environ.get('EXP54_SAMPLES') or 1000)
    if store is None and os.environ.get('EXP54_STORE'):
        sys.path.insert(0, str(here / 'coiled'))
        from store import Store
        store = Store(os.environ['EXP54_STORE'])
    return calib.run_smc(here, tag_of(arm, seed, max_runs, samples), rand_seed=seed, arm=None, samples=samples, max_runs=max_runs, ncpus=ncpus, store=store)


def main():
    cmd = sys.argv[1]
    if cmd == 'coverage':
        return 0 if coverage(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 2000) else 1
    if cmd == 'smc':
        smc(int(sys.argv[2]), int(sys.argv[3]), max_runs=int(sys.argv[4]) if len(sys.argv) > 4 else None)
        return 0
    errormsg = f'Unknown command {cmd!r}: expected coverage or smc'
    raise ValueError(errormsg)


if __name__ == '__main__':
    sys.exit(main())
