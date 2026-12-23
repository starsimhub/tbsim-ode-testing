"""
What one Coiled VM runs: one of exp 55's SMC runs (exp 50's task.py; one job per run, the run picked by EXP_UNIT). Adapted from Daniel Klein's rotasim task.py (branch smc_slice_dk,
calibration/experiments/dk01_india_cohort_smc_slice).

`launch.py submit` starts one job per run, each with one task, and passes the run's number as EXP_UNIT. This script

1. downloads the code bundle and the list of runs (units.json) from blob storage, both uploaded by launch.py;
2. runs, or resumes, run number EXP_UNIT (`run.py smc ARM SEED [MAX_RUNS]`) in a child process, which mirrors its checkpoints and result
   to blob storage under <prefix>/runs/ as they're written (EXP55_STORE; store.py);
3. copies the run's output to <prefix>/runs/logs/<tag>.log every minute and at the end.

If Azure takes a spot VM back, Coiled restarts the task on another VM (--max-retries), and step 2 resumes from the last finished stage, replaying
the batches already computed in the stage that was under way. Nothing is kept on the VM.

If the child ends badly (an error, or killed by the kernel), this script writes its exit code, the end of its output and the kernel log to
<prefix>/runs/crash/<tag>_<time>.txt, then exits with the same code so Coiled restarts it.

Settings arrive as environment variables from launch.py: COILED_STORAGE_ACCOUNT, EXP_CONTAINER, EXP_PREFIX, EXP_COMMIT, EXP_UNIT, NCPUS. For a test on the
laptop, EXP_STORE_ROOT gives a local folder in place of az://<container>/<prefix>, and EXP_BUNDLE_DIR where to unpack the bundle.
"""
import io
import os
import sys
import json
import time
import zipfile
import threading
import subprocess
from pathlib import Path

REL = 'experiments/55_treatment_parameters_and_coverage'


def main():
    task = int(os.environ.get('EXP_UNIT', os.environ.get('COILED_ARRAY_TASK_ID', 0)))
    top = os.environ.get('EXP_STORE_ROOT') or f"az://{os.environ['EXP_CONTAINER']}/{os.environ['EXP_PREFIX']}"
    root = Path(os.environ.get('EXP_BUNDLE_DIR') or Path.cwd() / 'bundle')
    if not (root / REL / 'run.py').exists(): # Only this script is shipped to the VM, so fetch the bundle before importing store.py from it
        if top.startswith('az://'):
            import adlfs
            from azure.identity import DefaultAzureCredential # The VM's managed identity: no keys anywhere
            fs = adlfs.AzureBlobFileSystem(account_name=os.environ['COILED_STORAGE_ACCOUNT'], credential=DefaultAzureCredential())
            blob = fs.cat_file(f"{top[len('az://'):]}/inputs/bundle.zip")
        else:
            blob = (Path(top) / 'inputs' / 'bundle.zip').read_bytes()
        zipfile.ZipFile(io.BytesIO(blob)).extractall(root)
    sys.path.insert(0, str(root / REL / 'coiled'))
    from store import Store, vm_metadata
    inputs = Store(f'{top}/inputs')
    unit = json.loads(inputs.read('units.json'))[task]
    tag = unit['tag']
    store = Store(f'{top}/runs')
    ncpus = int(os.environ.get('NCPUS') or os.cpu_count())
    env = dict(os.environ, PYTHONPATH=f'v4:{root / REL}', EXP55_NCPUS=str(ncpus), EXP55_SAMPLES=str(unit.get('samples', 1000)), # run.py imports exp55
               EXP55_ARM=str(unit.get('arm', 1)),
               EXP55_STORE=store.root, TBODE_REPO_COMMIT=os.environ.get('EXP_COMMIT', ''), MPLBACKEND='agg', SCIRIS_BACKEND='agg', PYTHONUNBUFFERED='1')
    cmd = [sys.executable, '-X', 'faulthandler', f'{REL}/run.py', 'smc', str(unit['seed'])] + ([str(unit['max_runs'])] if unit.get('max_runs') else [])
    log = root.parent / f'{tag}.log'
    prior = store.read(f'logs/{tag}.log') if store.exists(f'logs/{tag}.log') else b'' # A restarted task appends to the earlier attempts' log
    with open(log, 'wb') as f:
        f.write(prior + f'\n=== task {task} ({tag}) on {os.uname().nodename}, {vm_metadata()}, {ncpus} workers, start {time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())} UTC\n'.encode())
    stop = threading.Event()

    def push_log():
        while not stop.wait(60):
            store.push(log, f'logs/{tag}.log')

    threading.Thread(target=push_log, daemon=True).start()
    with open(log, 'ab') as f:
        proc = subprocess.Popen(cmd, cwd=root, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        for line in proc.stdout:
            if b'warn' in line.lower():
                continue
            sys.stdout.buffer.write(line)
            sys.stdout.flush()
            f.write(line)
            f.flush()
        code = proc.wait()
        f.write(f'=== exit code {code}, end {time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())} UTC\n'.encode())
    stop.set()
    store.push(log, f'logs/{tag}.log')
    if code != 0:
        note = f'exit code {code}' + (f' (killed by signal {-code})' if code < 0 else '') + '\n'
        try:
            note += 'kernel log, last lines:\n' + subprocess.run('dmesg | tail -15', shell=True, capture_output=True, text=True, timeout=20).stdout + '\n'
        except Exception as e:
            note += f'kernel log not readable: {e}\n'
        stamp = time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())
        store.write(f'crash/{tag}_{stamp}.txt', note.encode() + log.read_bytes()[-20000:])
    sys.exit(code)


if __name__ == '__main__':
    main()
