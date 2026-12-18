"""
The main version of the treatment calibration: the model per draw, the priors, the targets and the SMC sampler.

This is v14's treatment model on Starsim's cohort-aging ODE, calibrated by SMC (CONVENTIONS.md 8 and 9), as adopted after
`experiments/51_previously_treated_pre1995`: exp 51's arm 3 is `Space(arm=3)`, and `Space(arm=0)` drops unnotified private treatment before 1995.
Exps 46-51 built it in their own folders; this package is where it is developed from exp 52 on, so each experiment holds only its own changes.

- `pars`: the priors and the map from the unit cube to a parameter dict (`Space`), and on to the model's parameters (`to_pars`).
- `targets`: the 17 targets, their intervals and the likelihood.
- `model`: one draw, from parameters to every target (`draw`), with its pieces and the per-step series.
- `smc`: one SMC point (`score`), Starsim's SMC checkpointed after each stage (`smc_staged`), and one whole run (`run_smc`).

Reproduces exp 51's four arms exactly (`experiments/52_.../checks.py`). It is not imported by `import tbode4`, since it pulls in pandas and
SciPy's statistics: use `from tbode4 import calib`, or `from tbode4.calib import draw, Space, targets`.
"""
from . import pars, model, smc # The submodules first: the star imports below then bind `targets` to the dict, not to its module
from .pars import *
from .targets import *
from .model import *
from .smc import *
