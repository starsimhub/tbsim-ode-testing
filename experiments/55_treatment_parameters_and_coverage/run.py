"""
Exp 55's two arms (README), each a different way to write treatment coverage over time:

- **arm 1:** one curve of total coverage and one unnotified share of it, in place of notified coverage, the unnotified share's three parameters
  and the separate rate of private treatment before 1995;
- **arm 2:** the two calibrated coverage knots name total coverage rather than notified coverage, and nothing else changes.

    .../run.py coverage [n] [arm]
    .../run.py implied [arm]
    .../run.py smc SEED [max_runs] [arm]

with PYTHONPATH=v4:experiments/55_treatment_parameters_and_coverage. Stage 0's checks are in checks.py (arm 1) and checks2.py (arm 2). Stage 1
(coverage) runs on the laptop; stage 2 (SMC) on Coiled, one run per VM. Exp 54's arm 3 is the reference and is read from its own results.
Arm 1's outputs keep their plain names; arm 2's carry an `_arm2` suffix.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import sciris as sc

import tbode4
import exp55
from tbode4 import calib

here = Path(__file__).resolve().parent
ncpus = int(os.environ.get('EXP55_NCPUS') or 4) # The laptop's limit; a Coiled VM sets its own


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

def set_up(arm):
    """ Install an arm's space and the 20 adopted targets, and give the suffix its outputs carry """
    got = exp55.set_up() if arm == 1 else exp55.set_up2()
    return got.space, ('' if arm == 1 else f'_arm{arm}')


def coverage(n=2000, seed=50, arm=1):
    """ n prior draws (README, stage 1): each target's data interval against the prior predictive spread, and draws meeting every target """
    sp, sfx = set_up(arm)
    rng = np.random.default_rng(55000 + seed + 1000*(arm - 1))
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
    df.to_csv(here / f'coverage{sfx}.csv', index=False)
    sc.save(here / f'coverage{sfx}.obj', sc.objdict(z=Z, df=df, names=sp.names))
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
    sc.savetext(here / f'coverage{sfx}.out', text)
    print(text)
    return not fails


def implied_coverage(arm=2, n=5000, seed=51):
    """
    What an arm's priors imply for the quantities they no longer name directly (README, stage 1). Arm 2's two parameters name total coverage,
    so notified coverage is derived: the check is that its implied prior still spans the U(0.30, 0.95) the adopted model puts on it.
    """
    sp, sfx = set_up(arm)
    rng = np.random.default_rng(56000 + seed)
    rows = []
    for z in rng.random((n, len(sp.names))):
        x = sp.from_unit(z)
        s = exp55.rates_of(x, [2010.0, 2024.0])
        rows.append(dict(notified_2010=s.coverage[0], notified_2024=s.coverage[1],
                         total_2010=-np.expm1(-(s.theta[0] + s.unnotified[0])), total_2024=-np.expm1(-(s.theta[1] + s.unnotified[1]))))
    df = pd.DataFrame(rows)
    df.to_csv(here / f'coverage_implied{sfx}.csv', index=False)
    q = df.quantile([0, 0.025, 0.5, 0.975, 1]).round(3)
    head = (f'Implied priors, arm {arm}, {n:,} draws: annual coverage of symptomatic TB in 2010 and 2024, by notified courses and by '
            'courses of every kind, for people who really have TB.\n'
            'The adopted model puts U(0.30, 0.95) on notified coverage in 2024')
    text = head + '\n' + q.to_string()
    sc.savetext(here / f'coverage_implied{sfx}.out', text)
    print(text)
    return df


#%% Stage 2: SMC (Coiled)

def tag_of(seed, max_runs=None, samples=None, arm=1):
    """ The name of one SMC run, which names its checkpoints and its result file; a short test run is marked """
    return ('' if arm == 1 else f'arm{arm}_') + f'seed{seed}' + ('' if max_runs is None and samples in (None, 1000) else '_test')


def smc(seed, max_runs=None, samples=None, store=None, arm=None):
    """
    One SMC run, checkpointed after every stage and mirrored to blob storage (tbode4.calib.run_smc). On a Coiled VM the launcher sets
    EXP55_STORE (the store's root), EXP55_NCPUS, EXP55_SAMPLES and EXP55_ARM
    """
    arm = int(arm or os.environ.get('EXP55_ARM') or 1)
    set_up(arm)
    samples = int(samples or os.environ.get('EXP55_SAMPLES') or 1000)
    if store is None and os.environ.get('EXP55_STORE'):
        sys.path.insert(0, str(here / 'coiled'))
        from store import Store
        store = Store(os.environ['EXP55_STORE'])
    return calib.run_smc(here, tag_of(seed, max_runs, samples, arm), rand_seed=seed, arm=None, samples=samples, max_runs=max_runs, ncpus=ncpus,
                         store=store)


def main():
    cmd = sys.argv[1]
    if cmd == 'coverage':
        return 0 if coverage(int(sys.argv[2]) if len(sys.argv) > 2 else 2000, arm=int(sys.argv[3]) if len(sys.argv) > 3 else 1) else 1
    if cmd == 'implied':
        implied_coverage(arm=int(sys.argv[2]) if len(sys.argv) > 2 else 2)
        return 0
    if cmd == 'smc':
        smc(int(sys.argv[2]), max_runs=int(sys.argv[3]) if len(sys.argv) > 3 else None, arm=int(sys.argv[4]) if len(sys.argv) > 4 else None)
        return 0
    errormsg = f'Unknown command {cmd!r}: expected coverage, implied or smc'
    raise ValueError(errormsg)


if __name__ == '__main__':
    sys.exit(main())
