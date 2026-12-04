""" Figure for treatment_parameters: partial benefit after loss to follow-up, q(f), the revised Ryckman et al. 2024 curve (ltfu_partial_treatment_cure_note.md) and what the model applies by phase """
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import expit, logit

out = sys.argv[1] if len(sys.argv) > 1 else 'qf_shapes.png'
D = 6 # Course length, months
r = 0.05 # Relapse after a full course
psi, psi_sd = 2.5, 0.3 # Slope prior, Normal(2.5, 0.3)

def q(f, psi=psi):
    """ Chance of cure after loss to follow-up at fraction f of the course, relative to completing it """
    f = np.asarray(f, float)
    with np.errstate(divide='ignore'):
        return np.where(f > 0, (1 - expit(logit(r) - psi*np.log(f)))/(1 - r), 0.0)

def phase_mean(psi, edges):
    """ q averaged over each phase (fractions of the course between successive edges) """
    return np.array([q(np.linspace(a, b, 2001)[1:], psi).mean() for a, b in zip(edges[:-1], edges[1:])])

f = np.linspace(0, 1, 601)
lo, hi = psi + 1.96*psi_sd, psi - 1.96*psi_sd # A larger slope gives less cure
fig, ax = plt.subplots(figsize=(6.5, 3.6))
ax.fill_between(f*D, q(f, lo), q(f, hi), color='C0', alpha=0.2, lw=0, label='ψ, 95% prior interval (1.9–3.1)')
ax.plot(f*D, q(f), color='C0', lw=2, label='ψ = 2.5 (revised curve)')
ax.plot(np.array([0, 1/3, 2/3, 1])*D, [0, 0.70, 0.88, 1.0], '--', color='0.4', lw=1.5, label='Ryckman et al. 2024')
edges = np.array([0, 1/3, 2/3, 1])
ax.stairs(phase_mean(psi, edges), edges*D, baseline=None, color='C1', alpha=0.45, lw=6, label='As run: ψ = 2.5, averaged over\neach 2-month phase')
ax.set_xlabel('Months of treatment completed when lost to follow-up')
ax.set_ylabel('Chance of cure, relative to\ncompleting the course (q)')
ax.set_xlim(0, D)
ax.set_ylim(0, 1.02)
ax.set_xticks(range(D + 1))
ax.grid(alpha=0.3)
ax.legend(frameon=False, fontsize=8, loc='lower right')
fig.tight_layout()
fig.savefig(out, dpi=200)
print('saved', out, 'phase means at ψ = 2.5:', np.round(phase_mean(psi, edges), 3))
