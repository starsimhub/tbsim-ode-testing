# Exp 50's SMC runs on Coiled

Each SMC run goes on its own Coiled VM, and all of them run at once, as one `coiled batch run` job with one task per run. The pattern is adapted from Daniel Klein's rotasim experiment `dk01_india_cohort_smc_slice` (branch `smc_slice_dk`).

## How it works

- **Code:** `launch.py submit` zips the committed files a run needs, taken at HEAD (`BUNDLE` in `launch.py`), and refuses if any of them has uncommitted changes. It uploads the zip, with the list of runs (`units.json`), to Azure blob storage, then starts the job.
  - The file list was traced from every file a draw opens.
  - Exp 46's `demography_pop.obj` isn't committed, so each VM computes it once before its workers start.
- **On each VM, `task.py`:**
  - downloads the bundle;
  - runs `run.py smc ARM SEED` with one worker per vCPU;
  - copies the run's output to blob storage every minute.
- **Checkpoints:** `run.py` mirrors each run's checkpoints to blob storage as they're written (`EXP50_STORE`, `store.py`):
  - the state after every stage;
  - each stage's points;
  - each batch of likelihoods in the stage under way.
- **Restarts:** if Azure takes back a spot VM, Coiled restarts the task on another VM. The run resumes from the last finished stage and replays the batches already computed, so at most one batch is lost. A resumed run gives the same result as an unbroken one.
- **Crashes:** if a run exits with an error, `task.py` writes its exit code, the end of its output and the kernel log to `runs/crash/`.
- **Sign-in:** the storage account comes from `COILED_STORAGE_ACCOUNT` only. Coiled VMs sign in with the workspace's managed identity and the laptop with `az login`. There are no keys.
- **Software environment:** `tbode-v4-784457c8-blob`, built by `launch.py env` from v4's lock file (`environment.yml`), plus `coiled`, `adlfs`, `azure-identity` and `azure-storage-blob`. Coiled's own file transfer (`--sync`) works only on AWS, so it isn't used.

## Layout in the container

Everything goes in the project account's `outputs` container, under `tbsim-ode-testing/exp50/<run>/`. The account's `checkpoints` container is described as temporary and `archive` may be write-once, so neither is used. Under the run's folder, `inputs/` holds `bundle.zip` and `units.json`, and `runs/` holds:

- `<tag>/ckpt/`: `state.obj` and `points_*.obj`;
- `<tag>/batches/`;
- `results/smc_<tag>.obj`;
- `logs/<tag>.log`;
- `crash/`.

## Spot VMs

Spot VMs are Azure's spare machines, sold at about 18% of the on-demand price, which Azure can take back at short notice. A run that's taken back restarts automatically (`--max-retries`) and resumes from its checkpoints. Coiled credits (one per vCPU-hour) are the same either way.

**What we've seen (2026-12-17):**

- **Quota and capacity are different limits:**
  - **Quota** is how many spot vCPUs Coiled's subscription (`IDM Research 2`) may run at once: 1,200 in westus2, shared by every user, and 350 in each other US region.
  - **Capacity** is whether Azure has spare machines of the requested size, in that region, at that moment.
  - Quota can be read with `az vm list-usage --location westus2 --subscription "IDM Research 2"`. Capacity can't be seen from our accounts: Azure refuses placement scores and eviction rates, and we can't see the subscription's VMs.
- **Capacity changes quickly:**
  - Exp 50's production job asked for 8 `F32als_v7` spot VMs at 00:43 UTC and got 2; the other 6 fell back to on-demand after 34 seconds, about $12.50 per hour instead of about $3. Spot quota wasn't the limit: 352–576 of 1,200 were in use that evening.
  - A probe 25 minutes later got all 8 straight away.
  - Coiled's logs don't say why a VM fell back. Each run's log records its VM's priority (`Spot`, or blank for on-demand).
- **No spot VM has been taken back yet,** so automatic restart after a reclaim hasn't been seen on Coiled. Resuming is tested only on the laptop.
- **Don't hold spot VMs idle to test them:** quota and capacity are shared. The probe was stopped after 3 minutes once it had its answer.

**To try with the next real job** (user, 2026-12-17):

1. **Several VM sizes,** e.g. `--vm-type Standard_F32als_v7 --vm-type Standard_F32als_v6 --vm-type Standard_D32als_v6`. Capacity is per size, so this widens the pool. Needs an option in `launch.py`, and a check that each size gives the same results and similar speed.
2. **`--spot-policy spot`** (no fallback), logging the job's VM count every minute, to see whether Coiled keeps asking for missing spot VMs. Its documentation says retries after a capacity shortage work only on AWS, so on Azure the job may stay on the VMs it got first and run tasks in turns. The job timeout caps the wait.
3. **Other regions,** if the workspace is set up for them; ask Tony or the MoTech - DAI team, or try a 2-core job with `--region westus3`. Each has 350 spot vCPUs of quota.

## Commands

From the repo root, with `L` as defined in `launch.py`'s docstring:

    L env | plan | submit | status | collect | upload-ckpt   (see launch.py --help)

`plan` prints the expected time and cost. `submit` needs `--yes`, given once the plan and its estimate have been agreed.

## Tested (laptop, 2026-12-16)

The same test was run twice: once through `run.py` with a local folder as the store, and once end to end through `launch.py` and `task.py`, unpacking the bundle into fresh "VM" folders. Each time, the run was killed mid-stage, its local files were wiped, and it was restarted from the store alone. Both gave a result identical to an unbroken run in the population, log-likelihoods, log evidence, stages and every logged point. Only each draw's timing and memory differed. The result recorded the bundle's commit.
