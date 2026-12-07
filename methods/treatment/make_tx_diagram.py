""" Draft diagram for treatment_parameters: transitions and outcomes once someone starts treatment, in the table's symbols """
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

out = sys.argv[1] if len(sys.argv) > 1 else 'tx_diagram.png'
fig, ax = plt.subplots(figsize=(17.4, 10))
ax.set_xlim(0, 17.4)
ax.set_ylim(-2.2, 10.4)
ax.axis('off')

colours = dict(state='#DCE6F2', cure='#E2EFDA', fail='#F8E0DC', lost='#FFF2CC', sink='#E7E6E6', node='#FFFFFF')
who = '#7F7F7F'
target = '#7F7F7F' # Calibration targets that treatment informs, in the same grey

def box(x, y, text, kind='state', w=1.9, h=0.8, ls='-', size=10.5):
    ax.add_patch(FancyBboxPatch((x - w/2, y - h/2), w, h, boxstyle='round,pad=0.04,rounding_size=0.12', fc=colours[kind], ec='#404040', lw=1.3, ls=ls))
    ax.text(x, y, text, ha='center', va='center', fontsize=size)
    return dict(x=x, y=y, w=w, h=h)

def edge(b, side, dx=0.0, dy=0.0):
    """ A point on one side of a box (the side's midpoint, shifted by dx or dy) """
    p = dict(l=(b['x'] - b['w']/2, b['y']), r=(b['x'] + b['w']/2, b['y']), t=(b['x'], b['y'] + b['h']/2), b=(b['x'], b['y'] - b['h']/2))[side]
    return (p[0] + dx, p[1] + dy)

def arrow(p, q, label=None, lx=0, ly=0.18, size=9.5, rad=0.0, colour='#262626', ha='center'):
    ax.annotate('', xy=q, xytext=p, arrowprops=dict(arrowstyle='-|>', lw=1.2, color=colour, shrinkA=2, shrinkB=2, connectionstyle=f'arc3,rad={rad}'))
    if label:
        ax.text((p[0] + q[0])/2 + lx, (p[1] + q[1])/2 + ly, label, ha=ha, va='center', fontsize=size, color=colour,
                bbox=dict(fc='white', ec='none', pad=0.5, alpha=0.85))

def tag(x, y, text, ha='center', colour=who):
    """ How WHO's outcome data record this exit, or a calibration target """
    ax.text(x, y, text, ha=ha, va='center', fontsize=8.5, color=colour, style='italic')

# Starting treatment and the draw of a track
sym = box(1.15, 5.0, 'Symptomatic\nTB', h=1.0)
start = box(3.25, 5.0, 'Starts\ntreatment', kind='node', w=1.35, h=0.9, size=10)
arrow(edge(sym, 'r'), edge(start, 'l'), 'cov(t): rate\n−ln(1 − cov)', ly=0.85, size=8.5)
tag(1.15, 3.95, 'notified (× (1 + over_detection)\nin reported notifications)')
tag(1.15, 3.3, 'target: share\npreviously treated', colour=target)

# The two tracks, each 3 phases of w = 2 months (T = 6 months)
xs = [5.6, 7.85, 10.1]
phases = ['Phase 1\n0–2 months', 'Phase 2\n2–4 months', 'Phase 3\n4–6 months']
cure = [box(x, 7.4, p, kind='cure', w=1.6) for x, p in zip(xs, phases)]
fail = [box(x, 2.6, p, kind='fail', w=1.6) for x, p in zip(xs, phases)]
ax.text(xs[0] - 0.85, 8.05, 'Cure track', fontsize=11, weight='bold', color='#38761D', ha='left')
ax.text(xs[0] - 0.85, 1.95, 'Fail track', fontsize=11, weight='bold', color='#990000', ha='left')
arrow(edge(start, 't'), edge(cure[0], 'l'), 'c,\nset at the start', lx=-0.5, ly=0.5, size=9, rad=-0.2)
arrow(edge(start, 'b'), edge(fail[0], 'l'), '1 − c', lx=-0.35, ly=-0.35, size=9, rad=0.2)
for track in [cure, fail]:
    for a, b in zip(track[:-1], track[1:]):
        arrow(edge(a, 'r'), edge(b, 'l'))

# Deaths on treatment: early deaths (μ_0, phase 1) on both tracks; μ_f on the fail track in every phase
dcure = box(7.85, 9.55, 'Death on treatment', kind='sink', w=5.6, h=0.6)
dfail = box(7.85, 0.45, 'Death on treatment', kind='sink', w=5.6, h=0.6)
for i, b in enumerate(cure):
    arrow(edge(b, 't'), (b['x'], dcure['y'] - dcure['h']/2), 'μ_0 + b' if i == 0 else 'b', ly=0)
for i, b in enumerate(fail):
    arrow(edge(b, 'b'), (b['x'], dfail['y'] + dfail['h']/2), 'μ_0 + μ_f(t) + b' if i == 0 else 'μ_f(t) + b', ly=0)
tag(11.5, 9.55, 'WHO: died', ha='left')
tag(11.5, 0.45, 'WHO: died', ha='left')

# Loss to follow-up
lcure = box(7.85, 5.75, 'Lost to follow-up in phase k\n(cure depends on the phase)', kind='lost', w=4.4, h=0.75, size=9.5)
lfail = box(7.85, 4.15, 'Lost to follow-up', kind='lost', w=4.4, h=0.6, size=9.5)
for b in cure:
    arrow(edge(b, 'b'), (b['x'], lcure['y'] + lcure['h']/2), 'h(t)', ly=0)
for b in fail:
    arrow(edge(b, 't'), (b['x'], lfail['y'] - lfail['h']/2), 'h(t)', ly=0)
tag(5.4, 5.0, 'WHO: lost', ha='left')

# End of the course
ccomp = box(12.3, 7.4, 'Completes\n(cure track)', kind='cure', w=1.6)
fcomp = box(12.3, 2.6, 'Completes\n(fail track)', kind='fail', w=1.6)
arrow(edge(cure[-1], 'r'), edge(ccomp, 'l'))
arrow(edge(fail[-1], 'r'), edge(fcomp, 'l'))
tag(12.3, 8.05, 'WHO: success')

# Where people go afterwards
treated = box(15.2, 8.75, 'Treated\n(previously treated)', w=1.8)
relapsing = box(15.2, 6.4, 'Relapsing', w=1.8)
sym2 = box(15.2, 4.4, 'Symptomatic TB\n(starting state)', w=1.8, h=1.0, ls='--')
arrow(edge(ccomp, 't'), edge(treated, 'l'), 'durably cured', lx=-0.3, ly=0.3, rad=-0.15, size=9)
tag(15.2, 7.25, 'target: relapse by 12 months')
tag(15.2, 3.55, 'output: share previously\ntreated, of prevalent TB')
arrow(edge(relapsing, 'b'), edge(sym2, 't'), 'rate ln 2 / half-life\n(half-life 2.5–4.5 months)', ly=0.1, size=9)

# Losses: cured (cure track, share q_k) or back to symptomatic TB, retreated at the coverage rate
arrow(edge(lcure, 'r', dy=0.2), edge(ccomp, 'l', dy=-0.3), 'cured', lx=0.25, ly=-0.12, size=9, ha='left')
arrow(edge(lcure, 'r', dy=-0.2), edge(sym2, 'l', dy=0.3), 'not cured', lx=-0.9, ly=-0.25, size=9)
arrow(edge(lfail, 'r'), edge(sym2, 'l', dy=0.0))

# The fail track's completers: relapse (σ), or fail, recorded as failure (1 − κ) or as success (κ)
arrow(edge(fcomp, 't', dx=0.3), edge(sym2, 'l', dy=-0.3), 'fails, recorded as\n"completed": (1 − σ) κ', lx=-1.25, ly=0.1, size=9)
# Recorded failures restart at once: back to the start of a course, routed below the fail track
ax.plot([12.3, 12.3, 2.95, 2.95], [fcomp['y'] - fcomp['h']/2, 1.05, 1.05, 3.7], color='#262626', lw=1.2)
arrow((2.95, 3.6), (2.95, start['y'] - start['h']/2))
ax.text(12.45, 1.4, 'fails, recorded as failed:\n(1 − σ)(1 − κ), restarts at once', ha='left', va='center', fontsize=9)
ax.plot([13.1, 17.0, 17.0], [2.3, 2.3, 6.4], color='#262626', lw=1.2)
arrow((17.0, 6.4), edge(relapsing, 'r'))
ax.text(16.9, 2.75, 'relapses: σ', fontsize=9.5, va='center', ha='right')
tag(12.45, 1.95, 'WHO: success, except recorded failures', ha='left')

reinf = (15.2, 10.15)
arrow(edge(treated, 't'), reinf)
ax.text(15.2, 10.3, 'Reinfection at π × force of infection → latent infection', ha='center', va='bottom', fontsize=9)

# Key
key = ['c: cure-track share, durably cured if they complete: c = α × e in every year (the daily regimen; the 2017 switch is not modelled).',
       'Completers: durably cured c, relapse (1 − c) σ, fail (1 − c)(1 − σ).  h(t) solved from WHO\'s lost share, μ_f(t) from its died share, κ calibrated (η an output with a target).',
       'Deaths rule (decision 10): in each phase, the TB death hazard averaged over the tracks ≤ sym_dead (phase 1: μ_0 + (1 − c) μ_f ≤ sym_dead). Cure track: no TB death after month 2.',
       'b: background death (WPP, by age and sex). On treatment: natural history paused; no transmission; no reinfection (nor while relapsing).',
       'Back to symptomatic TB (dashed box, the same state as on the left): treatment starts again at the coverage rate. Recorded failures start a new course at once.',
       'Grey italics: how WHO\'s outcome data record each exit, and the calibration targets that treatment informs. A relapse is a new episode (counted in incidence); a failure is not.']
ax.text(0.1, -0.95, '\n'.join(key), ha='left', va='center', fontsize=9.5, linespacing=1.55)
ax.set_title('Treatment: transitions and outcomes from the start of a course (draft)', fontsize=13, loc='left', color='#1F3A5F')

fig.savefig(out, dpi=150, bbox_inches='tight')
print('saved', out)
