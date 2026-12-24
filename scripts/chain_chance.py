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
    """The chance for 0 <= t <= 300 and 2 <= r <= 100. Beyond that the terms leave the range of
    a float; chain_chance_reference.py has no such limit."""
    if not (0 <= t <= 300 and 2 <= r <= 100):
        raise ValueError(
            f"exact_p: t = {t}, r = {r} is outside the range it is right for"
        )

    def series(u):
        return math.fsum(u**j / math.factorial(j) for j in range(r - 1))

    def integral(f, end):
        return quad(f, 0, end, epsabs=0, epsrel=1e-11, limit=200)[0]

    z = math.exp(-t / r)
    a = r * integral(lambda s: s ** (r - 1) * math.exp(-s * z), 1)
    c = math.fsum(t**j / math.factorial(j) for j in range(1, r))
    # Past x = 40 the factor 1 - exp(-e^-x) is below 1e-17.
    end = min(t / r, 40)
    d = (
        r * integral(lambda x: -math.expm1(-math.exp(-x)) * series(t - r * x), end)
        if t
        else 0
    )
    return math.exp(-t) / math.factorial(r) * (a + c - d)
