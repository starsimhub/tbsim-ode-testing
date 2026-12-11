# Sims with a time-varying `ss.by` rate are never freed

**starsim** `origin/v4` @ `784457c8` (4.0.0rc7). Still present on 2026-12-10 at `origin/v4` @ `84ee4092` (4.0.0rc8) and on branch `v4-dec10` @ `e6ec08d2` (4.0.0).
**Status:** sent to Starsim (2026-12-10).

A sim whose module has a rate given as `ss.by(...)` with `ss.timeseries` values stays alive after it runs and every reference to it is dropped, even after `gc.collect()`. A process that runs many such sims grows without limit. With India's WPP demography (death and fertility rates by age and sex, varying by decade), each run of our model leaves about 150 MB behind. 150 worker processes, each running many draws of a calibration, filled 314 GB within a minute.

Constant rates, a plain `ss.timeseries` rate, and `ss.by` with constant values are all freed. Only the combination keeps the sim.

**To reproduce:**

```python
import gc, weakref
import pandas as pd
import starsim as ss

def ts():
    return ss.peryear(ss.timeseries({2000.0: 0.01, 2050.0: 0.02}, interpolation='linear'))

def run(rate):
    sim = ss.Sim(ss.SIR(beta=ss.peryear(0.5)), demographics=[ss.death(rate=rate)], solver='ode', start=2000, stop=2010,
                 dt=ss.months(1), total_pop=1.0, verbose=0)
    sim.stratify(sex=['female', 'male'])
    sim.run()
    return weakref.ref(sim)

cases = dict(
    constant      = lambda: ss.peryear(0.01),
    timeseries    = ts,
    by_constant   = lambda: ss.by(pd.DataFrame([dict(sex=s, value=ss.peryear(0.01)) for s in ['female', 'male']])),
    by_timeseries = lambda: ss.by(pd.DataFrame([dict(sex=s, value=ts()) for s in ['female', 'male']])),
)
for name, make in cases.items():
    refs = [run(make()) for _ in range(3)]
    gc.collect()
    print(name, 'sims still alive:', sum(r() is not None for r in refs), 'of 3')
```

Output:

```
constant sims still alive: 0 of 3
timeseries sims still alive: 0 of 3
by_constant sims still alive: 0 of 3
by_timeseries sims still alive: 3 of 3
```

**What holds them:** we didn't trace the path to a module-level object. In our runs, the retained sims were referenced from tuples of length 2 held by the `ss.timeseries` objects (`starsim/internals/parameters.py`), which suggests a per-sim cache on the time series inside `ss.by` that something global keeps alive.

**Workaround:** run each sim in a fresh process (e.g. `multiprocessing.Pool(..., maxtasksperchild=1)`), at the cost of forking for every run: about 30% of a 0.3-second run in our case.
