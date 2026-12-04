"""
Experiment 39: prototype posterior samplers for Starsim's sim.fit(), on a generic log-likelihood over the unit cube with a uniform prior.

- imis_classic(): exps 24/32's IMIS (Raftery and Bao 2010) on the unit cube: the baseline.
- imis(): IMIS on the logit scale, with fixes for a noisy likelihood (averaged runs, fresh runs to choose centres, a clean final sample) and
  Pareto-smoothed weights with k-hat.
- smc(): likelihood-tempered SMC: adaptive temperatures by ESS, resampling, and random-walk Metropolis moves with the particles' covariance.

A Target wraps the log-likelihood. For a noisy (stochastic) model, each point's estimate is the log of the mean likelihood over n_runs runs, an
unbiased estimate of the likelihood (what importance sampling and pseudo-marginal moves need). `noise=` adds synthetic noise to a
deterministic log-likelihood, unbiased on the likelihood scale (log-normal with mean 1), to test the samplers on noise of a known size.
"""
import warnings
import numpy as np
import scipy.special as sps
import sciris as sc

__all__ = ['Target', 'imis_classic', 'imis', 'smc', 'psis', 'weighted_quantile']


#%% The target

class Target:
    """
    A log-likelihood on the unit cube, with its cost counted in model runs

    Args:
        loglik (func): unit-cube points (rows) -> deterministic log-likelihoods (-inf for none)
        d (int): dimension
        noise (float): SD of synthetic noise on each run's log-likelihood (0 for none)
        n_runs (int): runs averaged (on the likelihood scale) per point
        budget (int): model runs allowed (the samplers stop at it)
    """
    def __init__(self, loglik, d, noise=0.0, n_runs=1, budget=np.inf, seed=0):
        self.loglik, self.d, self.noise, self.n_runs, self.budget = loglik, d, noise, n_runs, budget
        self.rng = np.random.default_rng(seed + 10_000) # The noise's own stream
        self.runs = 0
        return

    @property
    def spent(self):
        return self.runs >= self.budget

    def __call__(self, Z):
        """ Estimated log-likelihoods at unit-cube points Z (rows) """
        Z = np.atleast_2d(Z)
        self.runs += len(Z)*self.n_runs
        ll = np.asarray(self.loglik(Z), dtype=float)
        if self.noise > 0:
            s = self.noise
            eps = self.rng.normal(-s**2/2, s, size=(len(Z), self.n_runs)) # exp(eps) has mean 1: the likelihood estimate is unbiased
            ll = np.where(np.isfinite(ll), ll + sps.logsumexp(eps, axis=1) - np.log(self.n_runs), -np.inf)
        return ll


#%% Helpers

def to_cube(U):
    return sps.expit(U)


def logprior_u(U):
    """ Log-density on the logit scale of a uniform prior on the cube: the logistic density in each coordinate """
    return -np.sum(np.logaddexp(0, U) + np.logaddexp(0, -U), axis=1)


def mvn_logpdf(X, mean, chol):
    """ Log-density of a multivariate normal with Cholesky factor chol, at rows X """
    z = np.linalg.solve(chol, (X - mean).T)
    return -0.5*np.sum(z**2, axis=0) - np.sum(np.log(np.diag(chol))) - 0.5*len(mean)*np.log(2*np.pi)


def safe_chol(cov):
    d = len(cov)
    for jitter in [0, 1e-10, 1e-8, 1e-6, 1e-4]:
        try:
            return np.linalg.cholesky(cov + jitter*np.trace(cov)/d*np.eye(d))
        except np.linalg.LinAlgError:
            pass
    raise np.linalg.LinAlgError('covariance not positive definite')


def normalize(logw):
    ok = np.isfinite(logw)
    w = np.zeros(len(logw))
    if ok.any():
        w[ok] = np.exp(logw[ok] - logw[ok].max())
        w /= w.sum()
    return w


def ess(w):
    return 1/np.sum(w**2)


def weighted_quantile(x, w, q):
    i = np.argsort(x)
    x, w = x[i], w[i]
    cw = (np.cumsum(w) - 0.5*w)/w.sum()
    return np.interp(q, cw, x)


def gpd_fit(x):
    """ Generalized Pareto shape and scale (Zhang and Stephens 2009, with Vehtari et al.'s weakly informative prior on the shape), for x > 0 """
    x = np.sort(x)
    n = len(x)
    m = 30 + int(np.sqrt(n))
    prior = 3
    x_star = x[int(n/4 + 0.5) - 1]
    b = 1/x[-1] + (1 - np.sqrt(m/(np.arange(1, m + 1) - 0.5)))/prior/x_star
    k = np.mean(np.log1p(-b[:, None]*x), axis=1)
    lik = n*(np.log(-b/k) - k - 1)
    wb = 1/np.sum(np.exp(lik[None, :] - lik[:, None]), axis=1)
    b = np.sum(b*wb)
    k = np.mean(np.log1p(-b*x))
    sigma = -k/b
    k = (n*k + 10*0.5)/(n + 10) # Shrink towards 0.5
    return k, sigma


def psis(logw):
    """ Pareto-smoothed importance weights (Vehtari et al. 2024): normalized weights and k-hat (> 0.7: not reliable) """
    logw = np.asarray(logw, dtype=float)
    ok = np.isfinite(logw)
    lw = logw[ok] - logw[ok].max()
    n = len(lw)
    m = int(min(0.2*n, 3*np.sqrt(n)))
    order = np.argsort(lw)
    tail = order[-m:]
    cutoff = lw[order[-m - 1]]
    k, sigma = gpd_fit(np.exp(lw[tail]) - np.exp(cutoff))
    if np.isfinite(k):
        p = (np.arange(1, m + 1) - 0.5)/m
        q = np.exp(cutoff) + sigma/k*((1 - p)**(-k) - 1) if k != 0 else np.exp(cutoff) - sigma*np.log1p(-p)
        lw[tail] = np.minimum(np.log(q), 0) # Sorted tail replaced by the fitted quantiles, capped at the largest raw weight
    out = np.full(len(logw), -np.inf)
    out[ok] = lw
    return normalize(out), float(k)


#%% IMIS, as exps 24 and 32 (the baseline)

def imis_classic(target, n0=10_000, b=1_000, j=3_000, max_iter=300, seed=1, verbose=True):
    """ Exp 32's IMIS on the unit cube, with a budget: the baseline. Returns points, log-likelihoods, weights and a log """
    d = target.d
    rng = np.random.default_rng(seed)
    Z = rng.random((n0, d))
    ll = target(Z)
    dens = [] # (mean, chol) of each component
    csum = np.zeros(n0)
    prior_cov_inv = np.eye(d)*12.0
    log = []
    T = sc.timer()
    for it in range(max_iter + 1):
        n = len(Z)
        q = n0/n + (b/n)*csum
        inside = np.all((Z >= 0) & (Z <= 1), axis=1)
        w = normalize(np.where(inside & np.isfinite(ll), ll - np.log(q), -np.inf))
        unique = np.sum(1 - (1 - w)**j)
        log.append(dict(iteration=it, runs=target.runs, ess=ess(w), expected_unique=unique, max_ll=float(np.max(ll)), time=T.toc(output=True)))
        if verbose and it % 10 == 0:
            print(f'  IMIS-classic {it:3d}: runs {target.runs:8,}, ESS {ess(w):7.1f}, unique {unique:6.0f}/{(1 - np.exp(-1))*j:.0f}', flush=True)
        if unique >= (1 - np.exp(-1))*j or it == max_iter or target.runs + b*target.n_runs > target.budget:
            break
        i = int(np.argmax(w))
        diff = Z - Z[i]
        near = np.argsort(np.einsum('ij,jk,ik->i', diff, prior_cov_inv, diff))[:b]
        wn = w[near] + 1/n
        cov = np.cov(Z[near].T, aweights=wn/wn.sum()) + 1e-10*np.eye(d)
        chol = safe_chol(cov)
        dens.append((Z[i].copy(), chol))
        csum += np.exp(mvn_logpdf(Z, Z[i], chol))
        Znew = Z[i] + rng.standard_normal((b, d)) @ chol.T
        ok = np.all((Znew >= 0) & (Znew <= 1), axis=1)
        new_ll = np.full(b, -np.inf)
        if ok.any():
            new_ll[ok] = target(Znew[ok])
        Z = np.vstack([Z, Znew])
        ll = np.concatenate([ll, new_ll])
        csum = np.concatenate([csum, np.sum([np.exp(mvn_logpdf(Znew, m, c)) for m, c in dens], axis=0)])
    return sc.objdict(method='imis_classic', Z=Z, ll=ll, weights=w, log=log, runs=target.runs, time=T.toc(output=True), khat=psis(np.log(np.maximum(w, 1e-300)))[1])


#%% IMIS with fixes

def numeric_hessian(f, u, h):
    """ Hessian of f (rows -> values) at u by central differences, all points in one call """
    d = len(u)
    E = np.eye(d)*h
    pts = [u]
    for i in range(d):
        pts += [u + E[i], u - E[i]]
    pairs = [(i, j) for i in range(d) for j in range(i + 1, d)]
    for i, j in pairs:
        pts += [u + E[i] + E[j], u + E[i] - E[j], u - E[i] + E[j], u - E[i] - E[j]]
    v = f(np.array(pts))
    f0, H = v[0], np.empty((d, d))
    for i in range(d):
        H[i, i] = (v[1 + 2*i] - 2*f0 + v[2 + 2*i])/h**2
    for k, (i, j) in enumerate(pairs):
        a, b_, c, e = v[1 + 2*d + 4*k: 5 + 2*d + 4*k]
        H[i, j] = H[j, i] = (a - b_ - c + e)/(4*h**2)
    return H


def find_mode(target, u0, maxiter=100, h=1e-3):
    """ The highest point of log-likelihood + log-prior near u0 (L-BFGS-B, gradients by central differences in one call each), and the
    Gaussian there: (mode, Cholesky factor of the inverse Hessian, with no direction wider than the prior's) """
    from scipy.optimize import minimize
    d = len(u0)
    E = np.eye(d)*h

    def negpost(U):
        v = -(target(to_cube(U)) + logprior_u(U))
        return np.where(np.isfinite(v), v, 1e10)

    def fg(u):
        v = negpost(np.vstack([u, u + E, u - E]))
        return v[0], (v[1:d + 1] - v[d + 1:])/(2*h)

    opt = minimize(fg, u0, jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter))
    H = numeric_hessian(negpost, opt.x, 1e-2)
    lam, V = np.linalg.eigh((H + H.T)/2)
    lam = np.maximum(lam, 1/(np.pi**2/3)) # No direction wider than the prior's
    cov = (V/lam) @ V.T
    return opt.x, safe_chol(cov), float(-opt.fun)


def imis(target, n0=10_000, b=1_000, j=3_000, max_iter=300, optimize=0, recheck=5, n_final=None, smooth=True, seed=1, verbose=True):
    """
    IMIS on the logit scale of the cube, with fixes for a noisy likelihood. Differences from imis_classic():

    - **Logit scale:** components are Gaussian in logit(z), so no draw falls outside the bounds and components near a bound aren't cut off.
      The prior there is the logistic density, and it is the defensive component of the mixture.
    - **Optimization stage (`optimize=k`, Raftery and Bao 2010's IMIS-opt):** before the usual steps, k local optimizations from the best
      prior draws not yet near a mode, each giving a component at the mode with the inverse Hessian as its covariance; the b prior draws
      nearest each mode aren't used as starts again. For a deterministic target only (gradients by differences).
    - **Choosing a centre (noisy targets only):** the `recheck` heaviest points are run again with fresh seeds, and the centre is the one
      with the best fresh estimate, so a lucky estimate doesn't steer the proposal. Fresh estimates only steer: weights keep the first.
    - **A clean final sample (noisy targets only):** `n_final` fresh draws from the final mixture, each with fresh runs, weighted against
      that mixture. Luck while adapting then shapes only the proposal; the posterior's weights are unbiased given it.
    - **Pareto smoothing** of the final weights, with k-hat (above 0.7: the weights are not reliable).
    """
    d = target.d
    noisy = target.noise > 0
    rng = np.random.default_rng(seed)
    U = sps.logit(rng.random((n0, d)))
    ll = target(to_cube(U))
    lp = logprior_u(U)
    comps = [] # (mean, chol)
    lsum = np.full(n0, -np.inf) # Log of the sum over components of each component's density at each point
    prior_cov_inv = np.eye(d)/(np.pi**2/3) # The logistic's variance
    log = []
    T = sc.timer()

    def add_component(m, chol):
        nonlocal U, ll, lp, lsum
        comps.append((m.copy(), chol))
        Unew = m + rng.standard_normal((b, d)) @ chol.T
        new_ll = target(to_cube(Unew))
        lsum = np.logaddexp(lsum, mvn_logpdf(U, m, chol))
        lsum_new = sps.logsumexp(np.vstack([mvn_logpdf(Unew, mm, cc) for mm, cc in comps]), axis=0)
        U, ll, lp, lsum = np.vstack([U, Unew]), np.concatenate([ll, new_ll]), np.concatenate([lp, logprior_u(Unew)]), np.concatenate([lsum, lsum_new])

    if optimize and not noisy:
        used = np.zeros(n0, bool)
        for k in range(optimize):
            start = int(np.argmax(np.where(used | ~np.isfinite(ll[:n0]), -np.inf, ll[:n0])))
            mode, chol, best = find_mode(target, U[start])
            diff = U[:n0] - mode
            used[np.argsort(np.einsum('ij,jk,ik->i', diff, prior_cov_inv, diff))[:b]] = True
            used[start] = True
            add_component(mode, chol)
            if verbose:
                print(f'  IMIS optimization {k}: from ll {ll[start]:.2f} to log-posterior {best:.2f}, runs {target.runs:,}', flush=True)

    for it in range(max_iter + 1):
        n = len(U)
        logq = np.logaddexp(np.log(n0/n) + lp, np.log(b/n) + lsum) # The deterministic mixture: (n0·prior + b·Σ components)/n
        logw = np.where(np.isfinite(ll), ll + lp - logq, -np.inf)
        w = normalize(logw)
        unique = np.sum(1 - (1 - w)**j)
        log.append(dict(iteration=it, runs=target.runs, ess=ess(w), expected_unique=unique, max_ll=float(np.max(ll)), time=T.toc(output=True)))
        if verbose and it % 10 == 0:
            print(f'  IMIS {it:3d}: runs {target.runs:8,}, ESS {ess(w):7.1f}, unique {unique:6.0f}/{(1 - np.exp(-1))*j:.0f}', flush=True)
        reserve = (n_final or 0)*target.n_runs if noisy else 0
        if unique >= (1 - np.exp(-1))*j or it == max_iter or target.runs + (b + recheck*noisy)*target.n_runs + reserve > target.budget:
            break
        i = int(np.argmax(w))
        if noisy and recheck > 1:
            top = np.argsort(w)[-recheck:]
            i = int(top[np.argmax(target(to_cube(U[top])))])
        diff = U - U[i]
        near = np.argsort(np.einsum('ij,jk,ik->i', diff, prior_cov_inv, diff))[:b]
        wn = w[near] + 1/n
        add_component(U[i], safe_chol(np.cov(U[near].T, aweights=wn/wn.sum())))

    if noisy and n_final:
        # The final mixture: the prior with weight n0, each component with weight b (as above); draw from it and weight against it
        K = len(comps)
        probs = np.array([n0] + [b]*K, dtype=float)
        which = rng.choice(K + 1, size=n_final, p=probs/probs.sum())
        Uf = np.empty((n_final, d))
        Uf[which == 0] = sps.logit(rng.random(((which == 0).sum(), d)))
        for k, (m, c) in enumerate(comps):
            sel = which == k + 1
            Uf[sel] = m + rng.standard_normal((sel.sum(), d)) @ c.T
        llf = target(to_cube(Uf))
        lpf = logprior_u(Uf)
        parts = [np.log(n0) + lpf] + [np.log(b) + mvn_logpdf(Uf, m, c) for m, c in comps]
        logq = sps.logsumexp(np.vstack(parts), axis=0) - np.log(probs.sum())
        U, ll, logw = Uf, llf, np.where(np.isfinite(llf), llf + lpf - logq, -np.inf)
    w, khat = psis(logw) if smooth else (normalize(logw), psis(logw)[1])
    return sc.objdict(method='imis', Z=to_cube(U), ll=ll, weights=w, log=log, runs=target.runs, time=T.toc(output=True), khat=khat, n_comps=len(comps))


#%% Likelihood-tempered SMC

def systematic_resample(w, rng):
    n = len(w)
    pos = (rng.random() + np.arange(n))/n
    return np.minimum(np.searchsorted(np.cumsum(w), pos), n - 1)


def next_beta(ll, beta, target_ess):
    """ The next temperature: the largest at which the incremental weights' ESS is at least target_ess (bisection) """
    def ess_at(b):
        return ess(normalize(np.where(np.isfinite(ll), (b - beta)*ll, -np.inf)))
    if ess_at(1.0) >= target_ess:
        return 1.0
    lo, hi = beta, 1.0
    for _ in range(60):
        mid = (lo + hi)/2
        lo, hi = (mid, hi) if ess_at(mid) >= target_ess else (lo, mid)
    return lo


def smc(target, n=2_000, ess_frac=0.5, moved=0.95, max_moves=20, final_moves=3, scale=None, seed=1, verbose=True):
    """
    Likelihood-tempered SMC on the logit scale of the cube: a population of n particles drawn from the prior moves through
    prior × likelihood^β, from β = 0 to 1.

    - **Temperatures:** each next β keeps the incremental weights' ESS at `ess_frac`·n.
    - **Resampling:** systematic, at every temperature.
    - **Moves:** random-walk Metropolis with the particles' covariance, its scale adapted towards 0.234 acceptance; repeated until a
      particle has moved with chance at least `moved` (from the acceptances so far), up to `max_moves`. A particle keeps its likelihood
      estimate and each proposal has fresh runs (pseudo-marginal), so with a noisy target it is exact in the limit, and lucky estimates
      are left behind as the moves go on.
    - **At β = 1,** at least `final_moves` moves.

    Returns equally weighted particles, and the log of the evidence (the marginal likelihood), which comes free.
    """
    d = target.d
    rng = np.random.default_rng(seed)
    U = sps.logit(rng.random((n, d)))
    ll = target(to_cube(U))
    lp = logprior_u(U)
    beta, logZ = 0.0, 0.0
    scale = scale or 2.38/np.sqrt(d)
    log = []
    T = sc.timer()
    stage = 0
    while True:
        if beta < 1:
            alive = np.isfinite(ll)
            new = next_beta(ll, beta, ess_frac*alive.sum()) # Of the live particles: at β = 0, those with no likelihood (no endemic state) go
            inc = np.where(alive, (new - beta)*ll, -np.inf)
            logZ += sps.logsumexp(inc) - np.log(n)
            idx = systematic_resample(normalize(inc), rng)
            U, ll, lp = U[idx], ll[idx], lp[idx]
            beta = new
        chol = safe_chol(np.cov(U.T))
        stay = 1.0 # Chance a particle hasn't moved yet
        moves, accs = 0, []
        while moves < max_moves and (stay > 1 - moved or (beta == 1 and moves < final_moves)):
            if target.runs + n*target.n_runs > target.budget:
                break
            prop = U + scale*rng.standard_normal((n, d)) @ chol.T
            llp = target(to_cube(prop))
            lpp = logprior_u(prop)
            with np.errstate(invalid='ignore'):
                log_a = np.where(np.isfinite(llp), beta*(llp - ll) + lpp - lp, -np.inf)
            acc = np.log(rng.random(n)) < log_a
            U[acc], ll[acc], lp[acc] = prop[acc], llp[acc], lpp[acc]
            rate = acc.mean()
            accs.append(rate)
            stay *= 1 - rate
            scale *= np.exp(rate - 0.234) # Nudged towards the usual optimum acceptance
            moves += 1
        log.append(dict(stage=stage, beta=beta, runs=target.runs, moves=moves, acceptance=float(np.mean(accs)) if accs else np.nan,
                        scale=scale, max_ll=float(np.max(ll)), unique=len(np.unique(U[:, 0])), logZ=logZ, time=T.toc(output=True)))
        if verbose:
            l = log[-1]
            print(f'  SMC {stage:3d}: beta {beta:.5f}, runs {target.runs:8,}, moves {moves:2d}, acceptance {l["acceptance"]:.3f}, '
                  f'unique {l["unique"]:5d}, max ll {l["max_ll"]:.2f}, {l["time"]:.0f} s', flush=True)
        stage += 1
        if beta == 1 or target.runs + n*target.n_runs > target.budget:
            break
    return sc.objdict(method='smc', Z=to_cube(U), ll=ll, weights=np.full(n, 1/n), log=log, runs=target.runs, time=T.toc(output=True),
                      beta=beta, logZ=logZ, khat=np.nan, done=beta == 1)


def starsim(target, n=1000, seed=1, verbose=True):
    """
    Starsim's own SMC, `ss.fitting.smc()` (as `sim.fit(method='smc')` runs it), on the logit scale of the cube with the same
    uniform prior as `smc()`: a check that the code shipped in Starsim gives the prototype's posterior
    """
    import starsim as ss
    T = sc.timer()
    evaluate = lambda U, rng: target(to_cube(U))
    prior = lambda m, rng: sps.logit(rng.uniform(size=(m, target.d)))
    budget = None if not np.isfinite(target.budget) else int(target.budget)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        out = ss.fitting.smc(evaluate, logprior_u, prior, samples=n, max_runs=budget, rand_seed=seed, verbose=verbose)
    done = out.beta == 1
    log = [dict(stage=i, **st) for i, st in enumerate(out.stages)]
    return sc.objdict(method='starsim', Z=to_cube(out.z), ll=out.loglik, weights=np.full(len(out.z), 1/len(out.z)), log=log, runs=target.runs,
                      time=T.toc(output=True), khat=np.nan, done=done, beta=out.beta, log_evidence=out.log_evidence, warnings=[str(x.message) for x in w])
