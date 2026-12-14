"""Synthetic study planning. No clinical effect is estimated from these scenarios."""

from itertools import product

import numpy as np
from scipy.stats import binom


def observed(theta, d, e):
    """Two independent symmetric errors per pair."""
    q = theta / (1 + theta)
    a = d * q * (1 - e) ** 2 + d * (1 - q) * e**2 + (1 - d) * e * (1 - e)
    b = d * (1 - q) * (1 - e) ** 2 + d * q * e**2 + (1 - d) * e * (1 - e)
    return a + b, a / (a + b)


def thresholds(or_values, discordances, errors, maximum=4000):
    # Conditional two-sided exact tests for each possible discordant-pair count.
    m = np.arange(maximum + 1)
    k = binom.ppf(0.025, m, 0.5).astype(int)
    k -= (binom.cdf(k, m, 0.5) > 0.025).astype(int)
    for theta, d, e in product(or_values, discordances, errors):
        rho, q = observed(theta, d, e)
        v = binom.cdf(k, m, q) + binom.sf(m - k - 1, m, q)
        # Marginalize over one additional independent pair per recurrence.
        for n in range(1, maximum + 1):
            v = (1 - rho) * v[:-1] + rho * v[1:]
            if v[0] >= 0.8:
                yield theta, d, e, q / (1 - q), n, float(v[0])
                break
        else:
            raise ValueError("Increase the planning search limit")


def scenarios():
    return list(
        thresholds(
            [0.4, 0.5, 0.6, 0.7],
            [0.25, 0.4, 0.6],
            [0, 0.05, 0.10, 0.15, 0.20],
            maximum=10000,
        )
    )
