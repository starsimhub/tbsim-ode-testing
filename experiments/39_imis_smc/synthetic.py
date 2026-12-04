"""
Experiment 39: a synthetic 21-parameter posterior on the unit cube, with exact reference draws, to check the samplers before the TB model.

Shaped like exp 24's: a curved ridge (a banana), a straight ridge, narrow and broad Gaussians (some near a bound), 8 parameters the data
don't inform, and a region with no likelihood (as draws with no endemic state).
"""
import numpy as np
from scipy.stats import truncnorm

d = 21
bend = 2.5 # The banana: z1 = y + bend·(z0 − 0.5)²
gauss = dict(centre=np.array([0.2, 0.5, 0.8, 0.95, 0.97, 0.05, 0.5, 0.3]), sd=np.array([0.05, 0.02, 0.1, 0.03, 0.05, 0.04, 0.2, 0.01])) # Dims 2–9
ridge_sd = 0.02 # Dims 10–11: z10 + z11 ~ N(1, ridge_sd)
dead_below = 0.3 # Dim 20: no likelihood below this (as no endemic state)


def loglik(Z):
    Z = np.atleast_2d(Z)
    x, y = Z[:, 0], Z[:, 1] - bend*(Z[:, 0] - 0.5)**2
    ll = -0.5*((x - 0.5)/0.12)**2 - 0.5*((y - 0.3)/0.02)**2
    ll += np.sum(-0.5*((Z[:, 2:10] - gauss['centre'])/gauss['sd'])**2, axis=1)
    ll += -0.5*((Z[:, 10] + Z[:, 11] - 1)/ridge_sd)**2
    return np.where(Z[:, 20] >= dead_below, ll, -np.inf)


def reference(n=200_000, seed=0):
    """ Exact draws from the posterior (the prior is uniform on the cube) """
    rng = np.random.default_rng(seed)
    out = np.empty((n, d))
    # Banana: x ~ N(0.5, 0.12), y ~ N(0.3, 0.02), z1 = y + bend(x − 0.5)², rejected outside the cube
    got = 0
    while got < n:
        x = rng.normal(0.5, 0.12, 2*n)
        z1 = rng.normal(0.3, 0.02, 2*n) + bend*(x - 0.5)**2
        ok = (x >= 0) & (x <= 1) & (z1 >= 0) & (z1 <= 1)
        k = min(ok.sum(), n - got)
        out[got:got + k, 0], out[got:got + k, 1] = x[ok][:k], z1[ok][:k]
        got += k
    for j, (c, s) in enumerate(zip(gauss['centre'], gauss['sd'])):
        out[:, 2 + j] = truncnorm.rvs((0 - c)/s, (1 - c)/s, loc=c, scale=s, size=n, random_state=rng)
    got = 0
    while got < n:
        z10 = rng.random(2*n)
        z11 = 1 - z10 + rng.normal(0, ridge_sd, 2*n)
        ok = (z11 >= 0) & (z11 <= 1)
        k = min(ok.sum(), n - got)
        out[got:got + k, 10], out[got:got + k, 11] = z10[ok][:k], z11[ok][:k]
        got += k
    out[:, 12:20] = rng.random((n, 8))
    out[:, 20] = dead_below + (1 - dead_below)*rng.random(n)
    return out
