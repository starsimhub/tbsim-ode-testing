"""
Reproduction for proposal 11: in an analyzer's step(), people.auids and the people's own states (e.g. female) still include the
agents who died in the step, while people.alive and disease states leave them out. Starsim only. Run from the repo root:

    v4/.venv/bin/python proposals/11_analyzer_dead/repro.py
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
import numpy as np
import starsim as ss


class Counts(ss.Analyzer):
    """ Counts, in step(), of the agents in each list, and how many of them die in this step """
    def init_post(self):
        super().init_post()
        self.rows = []
        return

    def step(self):
        p, d = self.sim.people, self.sim.diseases.sis
        dying = p.dying()
        lists = dict(auids=p.auids, alive=p.alive.uids, female=p.female.uids, infected=d.I.uids)
        self.rows.append({k: (len(u), int(np.isin(dying, u).sum())) for k, u in lists.items()})
        return


sim = ss.Sim(n_agents=10_000, diseases=ss.SIS(beta=0, init_prev=0.5, dur_inf=ss.years(100)), demographics=ss.Deaths(death_rate=ss.peryear(100), rate_per=1000),
             start=2000, stop=2001, dt=ss.month, analyzers=Counts(), rand_seed=1, verbose=0)
sim.run()
res = sim.results
print(f'starsim {ss.__version__}. 10,000 agents, deaths at 100 per 1,000 per year, monthly steps; half infected (SIS, no transmission, no recovery)')
print('In step(), at each step: agents in each list (of whom dying in this step); then Starsim\'s results at the start of the next step\n')
print(f'{"step":>4} | {"auids":>13} | {"alive.uids":>13} | {"female.uids":>13} | {"infected.uids":>13} || {"alive":>6} {"female":>6} {"infected":>8}')
for i, r in enumerate(sim.analyzers[0].rows[:4]):
    cells = ' | '.join(f'{n:>6} ({k:>3})'.rjust(13) for n, k in r.values())
    print(f'{i:>4} | {cells} || {res.alive[i+1]:>6.0f} {res.female[i+1]:>6.0f} {res.sis.I[i+1]:>8.0f}')
