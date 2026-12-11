# `TB`'s bounds on `beta` refuse values above 50

**tbsim** `origin/v4` @ `1fa92cf`, **starsim** @ `784457c8` (4.0.0rc7).
**Status:** sent to tbsim (2026-12-10).

`tbsim.TB` declares

```python
beta = ss.par(ss.peryear(9.0), bounds=[0, 50], doc='Contacts per person per year (with homogeneous mixing; per contact with a network)')
```

Starsim checks every parameter against its bounds when a sim is built (`check_par_values()` in `starsim/solvers/build.py`), so any `beta` above 50 raises:

```
ValueError: the parameter "beta" of "tb" is peryear(69.1233), outside its bounds [0, 50].
```

This applies to both solvers, not only to fitting. We hit it when running a calibration with our own sampler and a log-uniform prior on `beta` of 2–100: 23% of prior draws failed to build. Values above 50 fit our targets badly, but a sampler still has to evaluate them.

**Suggestions,** either of:

- raise the upper bound (e.g. to 200), if 50 is meant as a validity limit;
- or, if it's meant as the default range for Starsim's fitting (where bounds act as a uniform prior), say in the doc that it's also enforced when a sim is built, and how to widen it.

**Workaround:** `tbsim.TB(beta=ss.par(ss.peryear(value), bounds=[0, 200]))`. The value is used exactly as before.

**A smaller point on the doc string:** with homogeneous mixing, `beta` is the effective contact rate: contacts per year that would infect a fully susceptible person, i.e. contacts × the chance each transmits. The force of infection is β·(κ·A + S), with states as shares. "Effective contacts per person per year" would read less like a count of physical contacts.
