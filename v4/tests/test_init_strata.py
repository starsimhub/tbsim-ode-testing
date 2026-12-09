"""
tbode4.check_init_strata(): TBTreat and TBTreatV12 refuse `init=` tables by age and sex unless the sim is stratified at least as finely
(exp 41: unstratified agents started with 34–44% of the ODE's prevalence, with no error from Starsim).
"""
import numpy as np
import pytest
import starsim as ss
import tbode4


def sim_for(cls, strat, solver='abm'):
    init = tbode4.init_table({'symptomatic': np.full((2, 101), 0.01)}, np.arange(101.0))
    kw = dict(n_agents=2000) if solver == 'abm' else dict(total_pop=1.0)
    sim = ss.Sim(cls(init=init), people=ss.population('India', year=1950, n_agents=kw.get('n_agents')), start=1950, stop=1951, solver=solver, verbose=0,
                 **({} if solver == 'abm' else kw))
    return sim.stratify(**strat) if strat else sim


@pytest.mark.parametrize('cls', [tbode4.TBTreat, tbode4.TBTreatV12])
def test_check_init_strata(cls):
    with pytest.raises(ValueError, match='stratified'):
        sim_for(cls, None).init()
    with pytest.raises(ValueError, match='edges'):
        sim_for(cls, dict(age=tbode4.age_edges(5.0), sex=tbode4.sexes)).init()
    sim_for(cls, dict(age=tbode4.age_edges(1.0), sex=tbode4.sexes)).init() # Single years: as the table
    sim_for(cls, dict(age=tbode4.age_edges(0.25), sex=tbode4.sexes), solver='ode').init() # Finer groups (the ODE's quarter years)
