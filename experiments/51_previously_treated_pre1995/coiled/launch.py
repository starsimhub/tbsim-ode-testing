"""
Exp 51's SMC runs on Coiled: one run per VM, each run its own `coiled batch run` job, so a run starts as soon as it gets a VM. Exp 50's launcher
(README.md there; adapted from Daniel Klein's rotasim launch.py) with several VM sizes, spot only by default, and a watcher (README, stage 2). From
the repo root:

    $L plan    --units production --vm-type A --vm-type B   # what would run, and an estimate of time and cost
    $L submit  --units smoke --run smoke-f32v7 --vm-type Standard_F32als_v7 --yes   # bundle the committed code, upload, start the jobs
    $L watch   --run prod1                                  # every 5 min: each job's state and VMs; resubmits a job Coiled ended without a result
    $L status  --run prod1                                  # stage, β and points of each run, from blob storage
    $L collect --run prod1                                  # download results and logs into experiments/51_previously_treated_pre1995/

where L is a shell function (zsh doesn't split a variable into words):

    L() { uv run --no-project --with coiled==1.135.6 --with adlfs==2026.8.0 --with azure-identity==1.27.0 --with sciris==3.7.0 --with pyyaml \
          python experiments/51_previously_treated_pre1995/coiled/launch.py "$@"; }

The storage account comes from COILED_STORAGE_ACCOUNT (never from code; Tess's project account is idmcoiledtryckman), the container from
--container or EXP51_CONTAINER (default: outputs), under tbsim-ode-testing/exp51/<run>/; the laptop signs in with `az login`. Code travels as a zip of committed files at HEAD; submit refuses if any of them has uncommitted changes.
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
PREFIX = 'tbsim-ode-testing/exp51' # This project's path in the container; a submission's files go under <PREFIX>/<run>/
SOFTWARE = 'tbode-v4-784457c8-blob' # v4's lock file (starsim 784457c8, tbsim 1fa92cf) plus coiled and the Azure storage packages
EXTRA = ['coiled==1.135.6', 'adlfs==2026.8.0', 'azure-identity==1.27.0', 'azure-storage-blob==12.31.1'] # As Daniel's tb-exp06 environment
PRICES = {'Standard_F64als_v7': (3.872, 0.716), 'Standard_F32als_v7': (1.936, 0.358), 'Standard_E64as_v6': (4.651, 0.861)} # $/h on-demand, spot (westus2); other sizes: about the same per vCPU

# What a run needs (exp 50's trace, 2026-12-16, plus exp 51's code): code from exps 24, 32, 36-37 and 46-51 and tbode4, exp 35's outcome schedule
# and exps 36-37's targets. Exp 46's demography_pop.obj isn't committed; a VM computes it once, before forking.
BUNDLE = ['v4/tbode4', 'experiments/24_treatment_calibration/calib.py', 'experiments/32_demography_calibration/calib.py', 'experiments/3[5-9]_*/*.py', 'experiments/4[0-9]_*/*.py', 'experiments/50_private_treatment/*.py',
          'experiments/51_previously_treated_pre1995/*.py', 'experiments/51_previously_treated_pre1995/coiled/*.py', 'experiments/35_treatment_outcomes/outcome_schedule.csv',
          'experiments/36_pulmonary_hivneg_targets/targets.csv', 'experiments/37_notif2019_coverage_bound/targets.csv']

UNITS = dict( # README, stage 2; smoke: one short capped run per VM size, the same points on each (tag ends in _test, as run.py's tag_of())
    smoke=[dict(arm=3, seed=9, max_runs=5000, tag='arm3_seed9_test')],
    production=[dict(arm=a, seed=1, tag=f'arm{a}_seed1') for a in [0, 1, 2, 3]],
    seed2=[dict(arm=3, seed=2, tag='arm3_seed2')], # The adopted arm's second seed (user, 2026-12-18)
)
vcpus_of = lambda vm: int(re.search(r'(\d+)', vm.split('_')[1]).group(1))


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
    container = a.container or os.environ.get('EXP51_CONTAINER') or CONTAINER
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
    """ Rough time and cost. Exp 50's full runs on Coiled ran 135,000–155,000 draws in the model at about 1.8 s each, with 82% of workers busy """
    sizes = {vcpus_of(v) for v in a.vm_type}
    assert len(sizes) == 1, f'VM types of one size only (vCPUs {sizes}), so every run has the same workers'
    vcpus = sizes.pop()
    ncpus = a.ncpus or vcpus
    hours = []
    for u in units:
        runs = min(u.get("max_runs") or 1e9, 150000)*(0.4 if u.get('max_runs') else 1) # Capped runs: ~40% of points fall outside the prior
        hours.append(runs*a.sec_per_draw/(ncpus*a.efficiency)/3600 + 0.1) # + start-up: VM, environment, numba compile
    od, spot = (1.936*vcpus/32, 0.358*vcpus/32) # $/h for an F32als_v7 per 32 vCPUs (PRICES), as an estimate for every size given
    print(f'{len(units)} run{"s" if len(units) > 1 else ""}, one job each, on any of {", ".join(a.vm_type)} ({vcpus} vCPU, {ncpus} workers), {a.spot_policy}, '
          f'up to {a.max_retries} restarts, timeout {a.job_timeout}')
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
    for k, u in enumerate(units):
        submit_one(a, k, u, commit, len(files), vcpus, inputs)


def submit_one(a, k, u, commit, nfiles, vcpus, inputs):
    """ One run as its own job (EXP_UNIT = its index in units.json), recorded in jobs.jsonl """
    vms = sum((['--vm-type', v] for v in a.vm_type), [])
    cmd = [str(Path(sys.executable).parent / 'coiled'), 'batch', 'run', '--workspace', WORKSPACE, '--software', SOFTWARE, '--name', f'tbsim-exp51-{a.run}-{u["tag"]}-{commit[:7]}',
           *vms, '--ntasks', '1', '--max-workers', '1', '--no-task-on-scheduler', '--spot-policy', a.spot_policy,
           '--max-retries', str(a.max_retries), '--job-timeout', a.job_timeout, '--no-implicit-file-upload',
           '--tag', 'project=tbsim-ode-testing', '--tag', 'experiment=51', '--tag', f'run={a.run}', '--tag', f'unit={u["tag"]}',
           '--env', f'COILED_STORAGE_ACCOUNT={os.environ["COILED_STORAGE_ACCOUNT"]}', '--env', f'EXP_CONTAINER={inputs.base.split("/")[0]}',
           '--env', f'EXP_PREFIX={PREFIX}/{a.run}', '--env', f'EXP_COMMIT={commit}', '--env', f'EXP_UNIT={k}', '--env', f'NCPUS={a.ncpus or vcpus}', 'python', 'task.py']
    out = subprocess.run(cmd, capture_output=True, text=True, cwd=HERE)
    cluster = re.search(r'Cluster ID:\s*(\d+)', out.stdout + out.stderr)
    record = dict(submitted=time.strftime('%Y-%m-%dT%H:%M:%S%z'), run=a.run, unit=k, tag=u['tag'], commit=commit, files=nfiles, vm_type=a.vm_type,
                  spot_policy=a.spot_policy, job_timeout=a.job_timeout, max_retries=a.max_retries, cluster_id=cluster.group(1) if cluster else None, returncode=out.returncode)
    with open(HERE / 'jobs.jsonl', 'a') as f:
        f.write(json.dumps(record) + '\n')
    if out.returncode or not cluster:
        sys.exit(f'coiled batch run did not report a cluster for {u["tag"]}:\n  ' + '\n  '.join((out.stdout + out.stderr).splitlines()[-15:]))
    print(f'Submitted {u["tag"]}: cluster {record["cluster_id"]}, commit {commit[:7]}, {nfiles} files')
    return record


def watch(a, units, every=300, alert_after=3600):
    """ README, stage 2: every 5 minutes, each job's state and VMs, logged to coiled/watch_<run>.log. A job that Coiled ends (stopped or error) without
    the run's result is resubmitted with the same settings (it resumes from its checkpoints). A run that has had no VM for an hour since its job
    was submitted is reported, and the watcher stops: moving it to on-demand needs the user's approval. Stops when every run has its result """
    import warnings
    import collections
    import coiled
    warnings.filterwarnings('ignore')
    cloud = coiled.Cloud(workspace=WORKSPACE)
    S = store(a, 'runs')
    inputs = store(a, 'inputs')
    units = json.loads(inputs.read('units.json'))
    logf = HERE / f'watch_{a.run}.log'

    def say(msg):
        line = f'{time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())} UTC  {msg}'
        print(line, flush=True)
        with open(logf, 'a') as f:
            f.write(line + '\n')

    def latest():
        jobs = [json.loads(x) for x in open(HERE / 'jobs.jsonl') if x.strip()]
        jobs = [j for j in jobs if j.get('run') == a.run and j.get('cluster_id') and 'unit' in j]
        return {j['unit']: j for j in jobs} # The latest job of each run
    first_vm = {}
    while True:
        jobs = latest()
        pending = 0
        for k, u in enumerate(units):
            if S.exists(f'results/smc_{u["tag"]}.obj'):
                say(f'{u["tag"]}: done')
                continue
            pending += 1
            j = jobs.get(k)
            if j is None:
                say(f'{u["tag"]}: no job recorded for this run')
                continue
            info = cloud.cluster_details(int(j['cluster_id']), workspace=WORKSPACE)
            state = (info.get('current_state') or {}).get('state')
            vms = collections.Counter((w.get('current_state') or {}).get('state') for w in info.get('workers', []))
            up = sum(n for s, n in vms.items() if s in ('started', 'ready', 'running'))
            types = sorted({((w.get('instance') or {}).get('instance_type_id') or '?') + (' spot' if (w.get('instance') or {}).get('spot') else '') for w in info.get('workers', [])})
            if up or S.exists(f'logs/{u["tag"]}.log'): # A VM now, or one that has run this run's task before
                first_vm.setdefault(k, time.time())
            say(f'{u["tag"]}: cluster {j["cluster_id"]} {state}, VMs {dict(vms)} {types}')
            if state in ('stopped', 'error'):
                say(f'{u["tag"]}: job ended without a result; resubmitting ({", ".join(a.vm_type)}, {a.spot_policy})')
                blob, commit, files = bundle()
                if commit != j['commit']:
                    say(f'{u["tag"]}: HEAD is {commit[:7]}, not the run\'s {j["commit"][:7]}; not resubmitting')
                    return
                submit_one(a, k, u, commit, len(files), vcpus_of(a.vm_type[0]), inputs)
                continue
            waited = time.time() - time.mktime(time.strptime(j['submitted'][:19], '%Y-%m-%dT%H:%M:%S'))
            if k not in first_vm and waited > alert_after:
                say(f'{u["tag"]}: no VM {waited/60:.0f} min after submission; stopping the watcher. Moving it to on-demand needs approval (README, stage 2)')
                print('\a', flush=True)
                return
        if not pending:
            say('every run has its result')
            return
        time.sleep(every)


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
    ap.add_argument('stage', choices=['env', 'plan', 'submit', 'watch', 'status', 'collect', 'upload-ckpt'])
    ap.add_argument('--run', help='Name of this submission; its folder in the container')
    ap.add_argument('--units', default='smoke', choices=list(UNITS))
    ap.add_argument('--container')
    ap.add_argument('--vm-type', action='append', help='Repeat for several sizes (all with the same vCPUs); default Standard_F32als_v7')
    ap.add_argument('--ncpus', type=int, help='Workers per VM (default: its vCPUs)')
    ap.add_argument('--spot-policy', default='spot', choices=['spot', 'spot_with_fallback', 'on-demand']) # Spot only; on-demand needs the user's approval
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
    a.vm_type = a.vm_type or ['Standard_F32als_v7']
    units = [dict(u) for u in UNITS[a.units]]
    for u in units: # Test overrides; run.py names any run with a cap or a non-default sample size *_test
        if a.samples:
            u['samples'] = a.samples
        if a.max_runs:
            u['max_runs'] = a.max_runs
        if a.samples or a.max_runs:
            u['tag'] = f'arm{u["arm"]}_seed{u["seed"]}_test'
    {'env': lambda: env(a), 'plan': lambda: plan(a, units), 'submit': lambda: submit(a, units), 'status': lambda: status(a, units),
     'watch': lambda: watch(a, units), 'collect': lambda: collect(a, units), 'upload-ckpt': lambda: upload_ckpt(a, units)}[a.stage]()
