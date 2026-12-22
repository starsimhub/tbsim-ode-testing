"""
The main version of the treatment calibration: the model per draw, the priors, the targets and the SMC sampler.

This is v14's treatment model on Starsim's cohort-aging ODE, calibrated by SMC (CONVENTIONS.md 8 and 9). Exps 46-51 built it in their own
folders; this package is where it is developed from exp 52 on, so each experiment holds only its own changes.

- **The adopted model** (user, 2026-12-21; `experiments/54_mortality_target_and_shape`, arm 3) is `use_adopted()`: exp 53's arm 2 with the
  untreated TB death rate falling exponentially rather than linearly, and a TB mortality / prevalence target in place of Mort_to_Inc.
  37 parameters, 20 targets.
- **Exp 53's arm 2** is `use_calibrated_inputs()`: exp 51's arm 3 plus the seven treatment inputs that used to be solved from WHO's recorded
  outcomes before each run, or held fixed, and a Dirichlet on those outcomes with three lost-share targets in place of `recorded_failure`.
- **Exp 51's model** is `Space(arm=3)` with `targets` as they stand: 30 parameters, 17 targets. `Space(arm=0)` drops unnotified private
  treatment before 1995. These stay the default, so exps 46-53 reproduce unchanged.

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
