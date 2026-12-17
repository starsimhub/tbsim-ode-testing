"""
Exp 50's SMC runs on Coiled: one run per VM, all at once, as one `coiled batch run` job. Adapted from Daniel Klein's rotasim launch.py (branch
smc_slice_dk, calibration/experiments/dk01_india_cohort_smc_slice). See README.md in this folder. From the repo root:

    $L env                                              # build the Coiled software environment from v4's lock file
    $L plan    --units smoke                            # what would run, and an estimate of time and cost
    $L submit  --units smoke --run smoke1 --yes         # bundle the committed code, upload, start the job; the laptop can then close
    $L status  --run smoke1                             # stage, β and points of each run, from blob storage
    $L collect --run smoke1                             # download results and logs into experiments/50_private_treatment/
    $L upload-ckpt --run prod1 --tag arm1_seed1 --src DIR   # seed a run with checkpoints made elsewhere (zebra), so it resumes

where L is a shell function (zsh doesn't split a variable into words):

    L() { uv run --no-project --with coiled==1.135.6 --with adlfs==2026.8.0 --with azure-identity==1.27.0 --with sciris==3.7.0 --with pyyaml \
          python experiments/50_private_treatment/coiled/launch.py "$@"; }

The storage account comes from COILED_STORAGE_ACCOUNT (never from code; Tess's project account is idmcoiledtryckman), the container from
--container or EXP50_CONTAINER (default: outputs), under tbsim-ode-testing/exp50/<run>/; the laptop signs in with `az login`. Code travels as a zip of committed files at HEAD; submit refuses if any of them has uncommitted changes.
"""
import io
import os
import re
import sys
import json
import time
import zipfile
import hashlib
import argparse
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
EXP = HERE.parent
WORKSPACE = 'idm-coiled-idmad-r2'
CONTAINER = 'outputs' # The project account's containers: inputs, outputs, checkpoints, archive (possibly write-once); everything goes in outputs
PREFIX = 'tbsim-ode-testing/exp50' # This project's path in the container; a submission's files go under <PREFIX>/<run>/
SOFTWARE = 'tbode-v4-784457c8-blob' # v4's lock file (starsim 784457c8, tbsim 1fa92cf) plus coiled and the Azure storage packages
EXTRA = ['coiled==1.135.6', 'adlfs==2026.8.0', 'azure-identity==1.27.0', 'azure-storage-blob==12.31.1'] # As Daniel's tb-exp06 environment
PRICES = {'Standard_F64als_v7': (3.872, 0.716), 'Standard_F32als_v7': (1.936, 0.358), 'Standard_E64as_v6': (4.651, 0.861)} # $/h on-demand, spot (westus2)

# What a run needs, traced with an audit hook on every file a draw opens, bytecode included (2026-12-16): code from exps 24, 32, 36-37 and 46-50 and
# tbode4, exp 35's outcome schedule and exps 36-37's targets. Exp 46's demography_pop.obj isn't committed; a VM computes it once, before forking.
BUNDLE = ['v4/tbode4', 'experiments/24_treatment_calibration/calib.py', 'experiments/32_demography_calibration/calib.py', 'experiments/3[5-9]_*/*.py', 'experiments/4[0-9]_*/*.py', 'experiments/50_private_treatment/*.py',
          'experiments/50_private_treatment/coiled/*.py', 'experiments/35_treatment_outcomes/outcome_schedule.csv',
          'experiments/36_pulmonary_hivneg_targets/targets.csv', 'experiments/37_notif2019_coverage_bound/targets.csv']

UNITS = dict( # README, stage 2; smoke: one short capped run (tag ends in _test, as run.py's tag_of())
    smoke=[dict(arm=4, seed=9, max_runs=20000, tag='arm4_seed9_test')],
    production=[dict(arm=a, seed=s, tag=f'arm{a}_seed{s}') for a, s in [(1, 1), (1, 2), (3, 1), (3, 2), (4, 1), (4, 2), (0, 1), (2, 1)]],
)


def git(*args):
    return subprocess.run(['git', *args], cwd=REPO, capture_output=True, text=True, check=True).stdout


def bundle():
    """ The committed files at HEAD as a zip; refuses if any has uncommitted changes """
    files = sorted(set(git('ls-files', '--', *[f':(glob){p}' if '*' in p else p for p in BUNDLE]).split()))
    dirty = git('status', '--porcelain', '--', *files).strip()
    if dirty:
        sys.exit('Uncommitted changes in what would run; commit first:\n' + dirty)
    commit = git('rev-parse', 'HEAD').strip()
    buf, shas = io.BytesIO(), {}
    with zipfile.ZipFile(buf, 'w', zipfile.ZIP_DEFLATED) as z:
        for f in files:
            data = subprocess.run(['git', 'show', f'HEAD:{f}'], cwd=REPO, capture_output=True, check=True).stdout
            z.writestr(f, data)
            shas[f] = hashlib.sha256(data).hexdigest()
        z.writestr('bundle_provenance.json', json.dumps(dict(commit=commit, files=shas), indent=1))
    return buf.getvalue(), commit, files


def store(a, sub=''):
    sys.path.insert(0, str(HERE))
    from store import Store
    if a.store_root: # A local folder, for tests on the laptop
        return Store(f'{a.store_root}/{a.run}' + (f'/{sub}' if sub else ''))
    container = a.container or os.environ.get('EXP50_CONTAINER') or CONTAINER
    return Store(f'az://{container}/{PREFIX}/{a.run}' + (f'/{sub}' if sub else ''))


def env(a):
    """ The Coiled software environment: v4's lock file exported as pinned requirements, plus EXTRA """
    req = subprocess.run(['uv', 'export', '--frozen', '--no-hashes', '--no-dev', '--no-emit-project', '--format', 'requirements-txt'],
                         cwd=REPO / 'v4', capture_output=True, text=True, check=True).stdout
    lines = [ln.strip() for ln in req.splitlines() if ln.strip() and not ln.lstrip().startswith(('#', '-e'))]
    lines = [ln for ln in lines if ln.split('==')[0] not in {e.split('==')[0] for e in EXTRA}] + EXTRA
    py = subprocess.run([str(REPO / 'v4/.venv/bin/python'), '-c', 'import platform; print(platform.python_version())'], capture_output=True, text=True, check=True).stdout.strip()
    import yaml
    (HERE / 'requirements.txt').write_text('\n'.join(lines) + '\n')
    yaml.safe_dump(dict(name=SOFTWARE, channels=['conda-forge'], dependencies=[f'python={py}', 'pip', dict(pip=lines)]), open(HERE / 'environment.yml', 'w'), sort_keys=False, width=250)
    print(f'{len(lines)} pinned packages, python {py}; building {SOFTWARE}')
    with open(HERE / 'env_create.log', 'w') as f:
        rc = subprocess.run([str(Path(sys.executable).parent / 'coiled'), 'env', 'create', '--name', SOFTWARE, '--workspace', WORKSPACE, '--conda', str(HERE / 'environment.yml')],
                            stdout=f, stderr=subprocess.STDOUT).returncode
    print(f'coiled env create: exit code {rc}; log in env_create.log')


def plan(a, units):
    """ Rough time and cost. Exp 49's full runs evaluated about 123,000 points in the model; a draw takes about 1.2 s on an idle core """
    vcpus = int(re.search(r'(\d+)', a.vm_type.split('_')[1]).group(1))
    ncpus = a.ncpus or vcpus
    hours = []
    for u in units:
        runs = min(u.get('max_runs') or 1e9, 123000)*(0.4 if u.get('max_runs') else 1) # Capped runs: ~40% of points fall outside the prior
        hours.append(runs*a.sec_per_draw/(ncpus*a.efficiency)/3600 + 0.1) # + start-up: VM, environment, numba compile
    od, spot = PRICES.get(a.vm_type, (float('nan'), float('nan')))
    print(f'{len(units)} run{"s" if len(units) > 1 else ""}, one per {a.vm_type} ({vcpus} vCPU, {ncpus} workers), {a.spot_policy}, up to {a.max_retries} restarts, timeout {a.job_timeout}')
    for u, h in zip(units, hours):
        print(f'  {u["tag"]:<18} arm {u["arm"]} seed {u["seed"]}' + (f', capped at {u["max_runs"]:,} points' if u.get('max_runs') else '') + f': ~{h:.1f} h')
    vmh = sum(hours)
    print(f'Estimate: ~{max(hours):.1f} h wall time, {vmh:.1f} VM-hours: Azure ~${vmh*spot:.0f} on spot, ~${vmh*od:.0f} on-demand; ~{vmh*vcpus:.0f} Coiled credits '
          f'(1 per vCPU-hour). Assumes {a.sec_per_draw} s per draw and {a.efficiency:.0%} of workers busy; the smoke run measures both.')
    return vcpus


def submit(a, units):
    blob, commit, files = bundle()
    vcpus = plan(a, units)
    if not a.yes:
        sys.exit('Nothing submitted: add --yes once the plan and estimate above have been agreed')
    inputs = store(a, 'inputs')
    inputs.write('bundle.zip', blob)
    inputs.write('units.json', json.dumps(units, indent=1).encode())
    if a.store_root:
        print(f'Bundle ({len(blob)/1e3:.0f} kB, {len(files)} files, commit {commit[:7]}) and units written to {inputs.root}; nothing submitted (--store-root)')
        return
    cmd = [str(Path(sys.executable).parent / 'coiled'), 'batch', 'run', '--workspace', WORKSPACE, '--software', SOFTWARE, '--name', f'tbsim-exp50-{a.run}-{commit[:7]}',
           '--vm-type', a.vm_type, '--ntasks', str(len(units)), '--max-workers', str(len(units)), '--no-task-on-scheduler', '--spot-policy', a.spot_policy,
           '--max-retries', str(a.max_retries), '--job-timeout', a.job_timeout, '--no-implicit-file-upload',
           '--tag', 'project=tbsim-ode-testing', '--tag', 'experiment=50', '--tag', f'run={a.run}',
           '--env', f'COILED_STORAGE_ACCOUNT={os.environ["COILED_STORAGE_ACCOUNT"]}', '--env', f'EXP_CONTAINER={inputs.base.split("/")[0]}',
           '--env', f'EXP_PREFIX={PREFIX}/{a.run}', '--env', f'EXP_COMMIT={commit}', '--env', f'NCPUS={a.ncpus or vcpus}', 'python', 'task.py']
    out = subprocess.run(cmd, capture_output=True, text=True, cwd=HERE)
    cluster = re.search(r'Cluster ID:\s*(\d+)', out.stdout + out.stderr)
    record = dict(submitted=time.strftime('%Y-%m-%dT%H:%M:%S%z'), run=a.run, commit=commit, files=len(files), units=units, vm_type=a.vm_type,
                  spot_policy=a.spot_policy, job_timeout=a.job_timeout, max_retries=a.max_retries, cluster_id=cluster.group(1) if cluster else None, returncode=out.returncode)
    with open(HERE / 'jobs.jsonl', 'a') as f:
        f.write(json.dumps(record) + '\n')
    if out.returncode or not cluster:
        sys.exit('coiled batch run did not report a cluster:\n  ' + '\n  '.join((out.stdout + out.stderr).splitlines()[-15:]))
    print(f'Submitted: cluster {record["cluster_id"]}, commit {commit[:7]}, {len(files)} files. Watch with: launch.py status --run {a.run}')


def status(a, units):
    import tempfile
    import sciris as sc
    S = store(a, 'runs')

    def load(rel):
        with tempfile.TemporaryDirectory() as d:
            (Path(d) / 'f.obj').write_bytes(S.read(rel))
            return sc.load(Path(d) / 'f.obj')

    for u in json.loads(store(a, 'inputs').read('units.json')) if store(a, 'inputs').exists('units.json') else units:
        t = u['tag']
        if S.exists(f'results/smc_{t}.obj'):
            line = 'done'
        elif S.exists(f'{t}/ckpt/state.obj'):
            st = load(f'{t}/ckpt/state.obj')
            line = f'{st["k"]} stage{"s" if st["k"] != 1 else ""} done, β = {st["beta"]:.4g}, {st["runs"]:,} points, {st["secs"]/60:.0f} min; {len(S.names(f"{t}/batches"))} batches into the next'
        else:
            line = 'not started' + (f'; {len(S.names(f"{t}/batches"))} batches' if S.names(f'{t}/batches') else '')
        crashes = [n for n in S.names('crash') if n.startswith(t + '_')]
        tail = S.read(f'logs/{t}.log').decode(errors='replace').strip().splitlines()[-1:] if S.exists(f'logs/{t}.log') else []
        print(f'{t:<18} {line}' + (f'; {len(crashes)} crash notes' if crashes else '') + (f'\n{"":<19}log: {tail[0][:150]}' if tail else ''))


def collect(a, units):
    S = store(a, 'runs')
    for n in S.names('results'):
        (EXP / n).write_bytes(S.read(f'results/{n}'))
        print(f'{n} -> {EXP.relative_to(REPO)}/')
    out = HERE / 'logs' / a.run
    for sub in ['logs', 'crash']:
        k = S.pull(sub, out / sub) if S.names(sub) else 0
        if k:
            print(f'{k} {sub} files -> {out.relative_to(REPO)}/{sub}/')


def upload_ckpt(a, units):
    S, src = store(a, 'runs'), Path(a.src)
    for sub in ['ckpt', 'batches']:
        d = src if sub == 'ckpt' else src / 'batches'
        for f in sorted(p for p in d.glob('*.obj') if p.is_file()):
            S.push(f, f'{a.tag}/{sub}/{f.name}')
            print(f'{f.name} -> {a.run}/runs/{a.tag}/{sub}/')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('stage', choices=['env', 'plan', 'submit', 'status', 'collect', 'upload-ckpt'])
    ap.add_argument('--run', help='Name of this submission; its folder in the container')
    ap.add_argument('--units', default='smoke', choices=list(UNITS))
    ap.add_argument('--container')
    ap.add_argument('--vm-type', default='Standard_F64als_v7')
    ap.add_argument('--ncpus', type=int, help='Workers per VM (default: its vCPUs)')
    ap.add_argument('--spot-policy', default='spot_with_fallback', choices=['spot', 'spot_with_fallback', 'on-demand'])
    ap.add_argument('--max-retries', type=int, default=8)
    ap.add_argument('--job-timeout', default='12 hours')
    ap.add_argument('--sec-per-draw', type=float, default=1.5)
    ap.add_argument('--efficiency', type=float, default=0.6)
    ap.add_argument('--store-root', help='A local folder in place of blob storage, for tests on the laptop (submit then only writes the inputs)')
    ap.add_argument('--samples', type=int, help='Override the SMC sample size (tests only)')
    ap.add_argument('--max-runs', type=int, help='Override the cap on points (tests only)')
    ap.add_argument('--tag', help='upload-ckpt: the run tag, e.g. arm1_seed1')
    ap.add_argument('--src', help='upload-ckpt: local checkpoint folder')
    ap.add_argument('--yes', action='store_true')
    a = ap.parse_args()
    units = [dict(u) for u in UNITS[a.units]]
    for u in units: # Test overrides; run.py names any run with a cap or a non-default sample size *_test
        if a.samples:
            u['samples'] = a.samples
        if a.max_runs:
            u['max_runs'] = a.max_runs
        if a.samples or a.max_runs:
            u['tag'] = f'arm{u["arm"]}_seed{u["seed"]}_test'
    {'env': lambda: env(a), 'plan': lambda: plan(a, units), 'submit': lambda: submit(a, units), 'status': lambda: status(a, units),
     'collect': lambda: collect(a, units), 'upload-ckpt': lambda: upload_ckpt(a, units)}[a.stage]()
