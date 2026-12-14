"""Exact covariance examples for a continuous within-person growth comparison.
No fitted quantities. All variables have already had person means removed.
Each stable response = shared factor + independent component, each variance 1.
The stable response covariance is [[2,1],[1,2]]. The response unit is the
same for both columns. Error is classical unless a persistent fraction is set.
"""

from math import sqrt

from support import table


def solve(a, b, c, y, z):
    det = a * c - b * b
    assert det > 0
    return ((c * y - b * z) / det, (a * z - b * y) / det)


def examples():
    out = []
    for effect in (0.0, -0.5):
        for err1, err2, share in (
            (0.0, 0.0, 0.0),
            (0.25, 0.25, 0.0),
            (0.25, 2.0, 0.0),
            (2.0, 0.25, 0.0),
            (0.25, 2.0, 0.5),
            (0.25, 2.0, 1.0),
        ):
            # outcome = -shared + effect*matching + independent residual (percentage points).
            y, z = -1 + effect * 2, -1 + effect
            target = solve(2, 1, 2, y, z)
            naive = solve(2 + err1, 1, 2 + err2, y, z)
            rep = solve(2 + share * err1, 1, 2 + share * err2, y, z)
            # standardization on a single noisy measurement vs stable variation.
            observed_std = naive[0] * sqrt(2 + err1) - naive[1] * sqrt(2 + err2)
            corr_std = rep[0] * sqrt(2 + share * err1) - rep[1] * sqrt(2 + share * err2)
            assert abs(target[0] - target[1] - effect) < 1e-12
            if share == 0:
                assert abs(corr_std - effect * sqrt(2)) < 1e-12
            out.append(
                [
                    effect,
                    err1,
                    err2,
                    share,
                    *naive,
                    naive[0] - naive[1],
                    rep[0] - rep[1],
                    observed_std,
                    corr_std,
                    effect * sqrt(2),
                ]
            )
    return table(
        "imposed_effect err_match err_control persistent_share naive_match naive_control naive_gap repeat_gap naive_std_gap repeat_std_gap target_std_gap",
        out,
    )
