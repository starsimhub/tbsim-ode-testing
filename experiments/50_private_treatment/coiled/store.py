"""
Where an SMC run on Coiled keeps its checkpoints and results: a local folder (laptop tests) or Azure blob storage (Coiled).
Adapted from Daniel Klein's rotasim store.py (branch smc_slice_dk, calibration/experiments/dk01_india_cohort_smc_slice).

    Store('/some/folder')              local folder
    Store('az://<container>/<prefix>') Azure blob storage

The storage account name comes from the environment variable COILED_STORAGE_ACCOUNT and nowhere else: all projects' Coiled VMs share one identity,
so a typed name could write into another project's account. No keys or tokens: a Coiled VM signs in with its managed identity, the laptop with
`az login`.

run.py keeps working on local files and mirrors them here: Store.pull() fills a local folder before a run starts or resumes, and Store.push() copies
each file up as soon as it's written, so a VM that's taken back loses only the batch in progress.
"""
import os
import sys
import json
import urllib.request
from pathlib import Path

IMDS = 'http://169.254.169.254/metadata/instance/compute?api-version=2021-02-01'


def vm_metadata():
    """ Azure instance metadata (VM size, Spot or Regular, region); empty when not on an Azure VM """
    try:
        req = urllib.request.Request(IMDS, headers={'Metadata': 'true'})
        d = json.load(urllib.request.urlopen(req, timeout=3))
        return {k: d.get(k) for k in ('vmSize', 'priority', 'location', 'zone')}
    except Exception:
        return {}


class Store:
    def __init__(self, root):
        self.root = str(root).rstrip('/')
        self.blob = self.root.startswith('az://')
        if self.blob:
            import adlfs
            from azure.identity import AzureCliCredential, DefaultAzureCredential
            account = os.environ.get('COILED_STORAGE_ACCOUNT') or sys.exit('COILED_STORAGE_ACCOUNT is not set: the storage account name comes from the environment only')
            cred = DefaultAzureCredential() if vm_metadata() else AzureCliCredential(process_timeout=60)
            self.fs = adlfs.AzureBlobFileSystem(account_name=account, credential=cred)
            self.base = self.root[len('az://'):]
        else:
            self.base = self.root
            Path(self.base).mkdir(parents=True, exist_ok=True)

    def _p(self, rel):
        return f'{self.base}/{rel}'

    def exists(self, rel):
        return self.fs.exists(self._p(rel)) if self.blob else Path(self._p(rel)).exists()

    def read(self, rel):
        return self.fs.cat_file(self._p(rel)) if self.blob else Path(self._p(rel)).read_bytes()

    def write(self, rel, data):
        """ Whole-object write; a local file is written beside its name and renamed, so readers never see half of it """
        if self.blob:
            self.fs.pipe_file(self._p(rel), data)
            return
        p = Path(self._p(rel))
        p.parent.mkdir(parents=True, exist_ok=True)
        tmp = p.with_name(p.name + '.tmp')
        tmp.write_bytes(data)
        os.replace(tmp, p)

    def names(self, rel):
        """ File names directly under rel """
        if self.blob:
            if not self.fs.exists(self._p(rel)):
                return []
            return sorted(p.rsplit('/', 1)[-1] for p in self.fs.ls(self._p(rel), detail=False) if self.fs.isfile(p))
        p = Path(self._p(rel))
        return sorted(q.name for q in p.iterdir() if q.is_file() and not q.name.endswith('.tmp')) if p.is_dir() else []

    def delete(self, rel):
        if self.blob:
            if self.fs.exists(self._p(rel)):
                self.fs.rm_file(self._p(rel))
        else:
            Path(self._p(rel)).unlink(missing_ok=True)

    def push(self, path, rel):
        """ Copy a local file up """
        self.write(rel, Path(path).read_bytes())

    def pull(self, rel, folder):
        """ Copy every file under rel into a local folder (not recursive); returns how many """
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=True)
        names = self.names(rel)
        for n in names:
            tmp = folder / (n + '.tmp')
            tmp.write_bytes(self.read(f'{rel}/{n}'))
            os.replace(tmp, folder / n)
        return len(names)
