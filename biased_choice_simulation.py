"""Rejection probabilities when the choice of instrument is biased.
Table 3 of the main paper and Table S9 of the Supplementary Material.

Usage: python biased_choice_simulation.py [replicates]   (default 5000; needs numpy)

Units are stored as arrays [replicate, stratum, pair, unit]; the last axis of the
potential treatments d and outcomes r is (T^a, C^a, T^b, C^b).
"""
import csv
import sys
import numpy as np

Z95 = 1.6448536269514722
# rows: switcher (never-taker under a), switcher (always-taker under a),
# always-complier, AT-NT, always-always-taker, NT-AT, always-never-taker
D_BY_STRATUM = np.array([[0, 0, 1, 0], [1, 1, 1, 0], [1, 0, 1, 0], [1, 1, 0, 0],
                         [1, 1, 1, 1], [0, 0, 1, 1], [0, 0, 0, 0]], float)


def potential_outcomes(rng, reps, n_strata, constant_effects, p=0.5, mu=0.0):
    shape = (reps, n_strata, 2, 2)
    if constant_effects:  # one pair of switchers and one pair of always-compliers
        first = rng.random((reps, n_strata, 1)) < 0.5
        sw = (rng.random((reps, n_strata, 2)) < 0.5).astype(int)
        s = np.stack([np.where(first, sw, 2), np.where(first, 2, sw)], axis=2)
        r0 = 0.1 * rng.standard_normal(shape)
        tau = np.where(s == 2, 0.5, 0.0)
    else:
        s = rng.choice(7, size=shape, p=[p / 2, p / 2] + [(1 - p) / 5] * 5)
        r0 = rng.standard_normal(shape)
        tau = rng.standard_normal(shape) + np.select([s <= 1, s == 2], [mu, 0.5], 0.1)
    d = D_BY_STRATUM[s]
    return d, r0[..., None] + tau[..., None] * d


def pair_difference(y, g, t):
    """Encouraged minus unencouraged, if the pair receives instrument g (0 = a, 1 = b)."""
    yt, yc = y[..., 2 * g], y[..., 2 * g + 1]
    return np.where(t == 1, yt[..., 0] - yc[..., 1], yt[..., 1] - yc[..., 0])


def studentize(v):
    return v.mean(1) / (v.std(1, ddof=1) / np.sqrt(v.shape[1]))


def rejections(rng, reps, n_strata, gamma, moderate, constant_effects):
    d, r = potential_outcomes(rng, reps, n_strata, constant_effects)
    contrast = lambda x: ((x[..., 2] - x[..., 3]) - (x[..., 0] - x[..., 1])).sum((1, 2, 3))
    lam = contrast(r) / contrast(d)                       # true switcher effect
    y = r - lam[:, None, None, None, None] * d
    t = rng.choice([-1, 1], size=(reps, n_strata, 2))
    ea, eb = pair_difference(y, 0, t), pair_difference(y, 1, t)
    v1 = eb[..., 1] - ea[..., 0]                          # A_i = 1: first pair gets a
    v0 = eb[..., 0] - ea[..., 1]                          # A_i = 0: first pair gets b
    top = gamma / (1 + gamma)
    pi = rng.uniform(0.5, top, (reps, n_strata)) if moderate else np.full((reps, n_strata), top)
    a = rng.random((reps, n_strata)) < np.where(v1 > v0, pi, 1 - pi)
    v = np.where(a, v1, v0)
    shrunk = v - (gamma - 1) / (gamma + 1) * np.abs(v)    # equation (6)
    return (studentize(v) >= Z95).sum(), (studentize(shrunk) >= Z95).sum()


def main(replicates=5000, seed=2026):
    rng = np.random.default_rng(seed)
    settings = [("moderate", True, False), ("largest", False, False),
                ("largest_constant", False, True)]
    with open("biased_choice_results.csv", "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["I", "Gamma"] + [f"{s[0]}_{m}" for s in settings for m in ("Thm1", "Thm3")])
        for n_strata in (100, 500, 1000):
            for gamma in np.round(np.arange(1.1, 2.01, 0.1), 1):
                row = [n_strata, gamma]
                for _, moderate, constant in settings:
                    batches = max(1, n_strata * replicates // 200000)
                    k = replicates // batches
                    n = np.sum([rejections(rng, k, n_strata, gamma, moderate, constant)
                                for _ in range(batches)], axis=0)
                    row += list(np.round(n / (k * batches), 4))
                out.writerow(row)
                print(*row, flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 5000)
