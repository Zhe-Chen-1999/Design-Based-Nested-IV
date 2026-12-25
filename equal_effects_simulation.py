"""Simulation of the test of equal effects (Theorem 2), Table 4 of the main paper.

Each unit is an always-complier with probability 0.4, a switcher with probability p
(half always-takers and half never-takers under the weaker instrument), and has each of
the four other patterns allowed by Assumptions 2 and 3 with probability (0.6 - p) / 4.
Outcomes without treatment are standard normal; effects are normal with unit variance.
Effects among always-compliers and switchers are centred within each replicate so that
their averages over the 4I units are exactly 0.5 and 0.5 + delta, so kappa = lambda
exactly when delta = 0. Instruments are assigned as in Assumption 1.

The test rejects H0: kappa = lambda when
    I^{1/2} |h(Wbar)| / {grad h(Wbar)' S_W grad h(Wbar)}^{1/2} >= z_{0.975},
with W_i = (D_i^a, R_i^a, D_i^b, R_i^b) and h(x) = x4/x3 - x2/x1.

Usage: python equal_effects_simulation.py   (writes equal_effects_simulation.csv)
"""
from statistics import NormalDist

import numpy as np
import pandas as pd

Z975 = NormalDist().inv_cdf(0.975)

# patterns (d_Ta, d_Ca, d_Tb, d_Cb): always-complier, switcher (AT under a),
# switcher (NT under a), AT-then-NT, AT under both, NT-then-AT, NT under both
PATS = np.array([(1, 0, 1, 0), (1, 1, 1, 0), (0, 0, 1, 0), (1, 1, 0, 0),
                 (1, 1, 1, 1), (0, 0, 1, 1), (0, 0, 0, 0)])


def one_batch(I, p_aco, p_sw, delta, reps, rng, mu_aco=0.5, mu_other=0.1):
    p_rest = (1 - p_aco - p_sw) / 4
    probs = np.array([p_aco, p_sw / 2, p_sw / 2, p_rest, p_rest, p_rest, p_rest])
    n = 4 * I
    typ = rng.choice(7, size=(reps, n), p=probs)
    d = PATS[typ]
    r0 = rng.standard_normal((reps, n))
    eff = rng.standard_normal((reps, n)) + mu_other
    is_aco = typ == 0
    is_sw = (typ == 1) | (typ == 2)
    e_aco = rng.standard_normal((reps, n))
    e_sw = rng.standard_normal((reps, n))
    for mask, e, target in ((is_aco, e_aco, mu_aco), (is_sw, e_sw, mu_aco + delta)):
        cnt = mask.sum(1, keepdims=True)
        m = np.where(mask, e, 0).sum(1, keepdims=True) / np.maximum(cnt, 1)
        eff = np.where(mask, e - m + target, eff)
    r1 = r0 + eff
    rTa = np.where(d[..., 0] == 1, r1, r0)
    rCa = np.where(d[..., 1] == 1, r1, r0)
    rTb = np.where(d[..., 2] == 1, r1, r0)
    rCb = np.where(d[..., 3] == 1, r1, r0)
    kappa = (rTa - rCa).sum(1) / (d[..., 0] - d[..., 1]).sum(1)
    lam = (((rTb - rCb) - (rTa - rCa)).sum(1)
           / ((d[..., 2] - d[..., 3]) - (d[..., 0] - d[..., 1])).sum(1))

    # Assumption 1: units 4i..4i+3; pair 1 = units 0,1 and pair 2 = units 2,3 of a stratum
    sh = (reps, I)
    A = rng.integers(0, 2, sh)    # 1 if pair 1 receives the weaker instrument
    t1 = rng.integers(0, 2, sh)   # encouraged unit of pair 1
    t2 = rng.integers(0, 2, sh)   # encouraged unit of pair 2

    def strata(x):
        return x.reshape(reps, I, 4)

    dTa, dCa, dTb, dCb = (strata(d[..., k]) for k in range(4))
    RTa, RCa, RTb, RCb = strata(rTa), strata(rCa), strata(rTb), strata(rCb)

    def pair_diff(T, C, pair, tenc):
        e = 2 * pair + tenc
        o = 2 * pair + 1 - tenc
        return (np.take_along_axis(T, e[..., None], 2)[..., 0]
                - np.take_along_axis(C, o[..., None], 2)[..., 0])

    pa = np.where(A == 1, 0, 1)
    pb = 1 - pa
    ta = np.where(A == 1, t1, t2)
    tb = np.where(A == 1, t2, t1)
    W = np.stack([pair_diff(dTa, dCa, pa, ta), pair_diff(RTa, RCa, pa, ta),
                  pair_diff(dTb, dCb, pb, tb), pair_diff(RTb, RCb, pb, tb)], -1)
    Wbar = W.mean(1)
    Wc = W - Wbar[:, None, :]
    S = np.einsum('rik,ril->rkl', Wc, Wc) / (I - 1)
    x1, x2, x3, x4 = Wbar.T
    h = x4 / x3 - x2 / x1
    g = np.stack([x2 / x1 ** 2, -1 / x1, -x4 / x3 ** 2, 1 / x3], -1)
    se = np.sqrt(np.einsum('rk,rkl,rl->r', g, S, g))
    stat = np.sqrt(I) * np.abs(h) / se
    return dict(stat=stat, h=h, se=se, kappa=kappa, lam=lam)


def simulate(I, p_aco, p_sw, delta, reps, rng):
    chunk = max(1, 200000 // I)
    parts = [one_batch(I, p_aco, p_sw, delta, min(chunk, reps - s), rng)
             for s in range(0, reps, chunk)]
    return {k: np.concatenate([p[k] for p in parts]) for k in parts[0]}


def main(reps=2000, seed=20261219, p_aco=0.4, out='equal_effects_simulation.csv'):
    rng = np.random.default_rng(seed)
    rows = []
    for I in (100, 500, 1000):
        for p_sw in (0.2, 0.4):
            for delta in (0.0, 0.25, 0.5, 1.0):
                o = simulate(I, p_aco, p_sw, delta, reps, rng)
                rej = o['stat'] >= Z975
                rows.append(dict(
                    I=I, p_aco=p_aco, p_sw=p_sw, delta=delta,
                    reject_pct=100 * rej.mean(),
                    se_reject=100 * np.sqrt(rej.mean() * (1 - rej.mean()) / reps),
                    sd_rootI_h=np.sqrt(I) * o['h'].std(ddof=1),
                    mean_rootI_se=o['se'].mean(),
                    mean_kappa=o['kappa'].mean(), mean_lambda=o['lam'].mean(),
                    max_abs_true_gap_minus_delta=np.abs(o['lam'] - o['kappa'] - delta).max()))
    tab = pd.DataFrame(rows)
    tab.to_csv(out, index=False)
    return tab


if __name__ == '__main__':
    print(main().round(3).to_string(index=False))
