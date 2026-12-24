#!/usr/bin/env python3
"""Print the high-precision chain values that the unit tests in src/rust/search.rs expect.

`karlin_altschul_sum_ln_p` there writes the chance that the r best regions of an unrelated
pair all score above 0 and sum to t or more as

    P = e^-t / r! x (A + C - D),   S(w) = sum of w^j / j! over j = 0..r-2
    A = r x integral of s^(r-1) exp(-s z) over s in 0..1,   z = e^(-t/r)
    C = integral of S(w) over w in 0..t
    D = integral of (1 - exp(-e^(-v/r))) S(t - v) over v in 0..t

and integrates D numerically. Here nothing is integrated numerically. A is an incomplete gamma
function with a closed form. For D, 1 - exp(-y) = y - y^2/2! + y^3/3! - ... with y = e^(-v/r),
and the integral of e^(-kv/r) (t - v)^j / j! follows from the one for j - 1 by parts. Those
steps lose hundreds of digits to cancellation, so they are done with 400 + t + r log10(r) digits.
The series stops at 59 terms, so ln P is right to about 80 digits.

    python scripts/chain_chance_reference.py      # takes about a second

Needs mpmath, which the environment files do not include: pip install mpmath.
"""

import mpmath as mp

# (t, r) of test_sum_ln_p_matches_high_precision_values.
TEST_POINTS = [
    ("0.4", 2),
    ("0.5", 3),
    ("3", 4),
    ("4", 5),
    ("4.8", 2),
    ("4.8", 3),
    ("40", 6),
    ("2000", 2),
    ("3000", 120),
]


def ln_p(t, r):
    """ln P for r >= 2 regions summing to t > 0 or more; t is a string or an mpf."""
    mp.mp.dps = int(400 + mp.mpf(t) + r * mp.log10(r))
    t = mp.mpf(t)
    z = mp.exp(-t / r)
    poisson_below_r = mp.exp(-z) * mp.fsum(z**j / mp.factorial(j) for j in range(r))
    a = mp.factorial(r) * (1 - poisson_below_r) / z**r
    c = mp.fsum(t**j / mp.factorial(j) for j in range(1, r))
    d = mp.mpf(0)
    for k in range(1, 60):  # 1/60! is about 1e-82
        rate = mp.mpf(k) / r
        integral = (1 - mp.exp(-rate * t)) / rate
        total = integral
        for j in range(1, r - 1):
            integral = (t**j / mp.factorial(j) - integral) / rate
            total += integral
        d += (-1) ** (k + 1) * total / mp.factorial(k)
    return -t - mp.log(mp.factorial(r)) + mp.log(a + c - d)


def main():
    for t, r in TEST_POINTS:
        value = ln_p(t, r)
        print(
            f"t = {t}, r = {r}: ln P = {mp.nstr(value, 17)}, P = {mp.nstr(mp.exp(value), 17)}"
        )
    mp.mp.dps = 60
    # test_chain_regions_spans_a_one_residue_deletion: lambda 0.5, runs of 9 and 15,
    # K m n_t = 0.03 x 25 x 24 = 18, 100 targets.
    deletion = 12 - 2 * mp.log(18)
    print("one-residue deletion: E =", mp.nstr(100 * mp.exp(ln_p(deletion, 2)), 17))
    # test_chain_regions_joins_one_diagonal_within_gap: lambda 0.5, two runs of 12,
    # K m n_t = 0.03 x 25 x 25 = 18.75, 100 targets.
    print("one flip: E =", mp.nstr(100 * mp.exp(ln_p(12 - 2 * mp.log("18.75"), 2)), 17))
    # test_search_chains_regions_when_asked: Pr(same) = 314/625 at mismatch penalty 9, two
    # runs of 12, K m n_t = 0.03 x 25 x 25 = 18.75, one target.
    same = mp.mpf(314) / 625
    lam = mp.findroot(
        lambda x: same * mp.exp(x) + (1 - same) * mp.exp(-9 * x) - 1,
        0.99 * mp.log(1 / same),
    )
    print(
        "searcher: E =", mp.nstr(mp.exp(ln_p(2 * (12 * lam - mp.log("18.75")), 2)), 17)
    )
    # test_chain_regions_lets_the_closing_region_join_after_a_weak_end_is_dropped: lambda 2,
    # two runs of 5, K m n_t = 0.584 x 25 x 25 = 365, 100 targets.
    print("S1 and S2: E =", mp.nstr(100 * mp.exp(ln_p(20 - 2 * mp.log(365), 2)), 17))


if __name__ == "__main__":
    main()
