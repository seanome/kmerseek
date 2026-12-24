"""Chance that r regions of an unrelated pair, each with lambda S - ln(K m n_t) above 0, sum
to t nats or more: the exact value kmerseek uses and the large-t form it used up to 0.6.1.

`exact_p` is `karlin_altschul_sum_p` in src/rust/search.rs, which holds the derivation; it is
written again here, with scipy's adaptive integration, so that the figures and checks do not
take the value they check from kmerseek.
"""

import functools
import math

from scipy.integrate import quad


def large_t_p(t, r):
    """Karlin and Altschul's published tail, e^-t t^(r-1) / (r! (r-1)!). Right for a large t."""
    return math.exp(-t + (r - 1) * math.log(t) - math.lgamma(r + 1) - math.lgamma(r))


@functools.lru_cache(maxsize=None)
def exact_p(t, r):
    """The chance for t >= 0 and r >= 2. Every power t^j / j! is divided by the largest one,
    exp(ln_max), so that none leaves the range of a float; a chance below 1e-308 is 0.
    """
    if t < 0 or r < 2:
        raise ValueError(f"exact_p: needs t >= 0 and r >= 2, not t = {t}, r = {r}")

    def ln_term(u, j):
        """ln(u^j / j!)"""
        if j == 0:
            return 0.0
        return j * math.log(u) - math.lgamma(j + 1) if u > 0 else -math.inf

    ln_max = max(ln_term(t, j) for j in range(r))

    def series(u, powers):
        return math.fsum(math.exp(ln_term(u, j) - ln_max) for j in powers)

    def integral(f, end):
        return quad(f, 0, end, epsabs=0, epsrel=1e-11, limit=200)[0]

    z = math.exp(-t / r)
    a = r * integral(lambda s: s ** (r - 1) * math.exp(-s * z), 1) * math.exp(-ln_max)
    c = series(t, range(1, r))
    # Past x = 40 the factor 1 - exp(-e^-x) is below 1e-17.
    end = min(t / r, 40)
    d = (
        r
        * integral(
            lambda x: -math.expm1(-math.exp(-x)) * series(t - r * x, range(r - 1)), end
        )
        if t
        else 0
    )
    return math.exp(ln_max - t - math.lgamma(r + 1) + math.log(a + c - d))
