"""Reconcile the spatial residual, both threshold edges, and the jerk ledger on one cut."""

import sys
from pathlib import Path

import numpy as np

from ledger import integral, read, save


def reconcile(a, m, p):
    np.testing.assert_array_equal(a.k, m.k)
    np.testing.assert_array_equal(a.k, p.k)
    np.testing.assert_allclose(a.t, m.t, rtol=1e-13)
    np.testing.assert_allclose(a.t, p.t, rtol=1e-13)
    assert np.min([m.m, m.mraw, m.ctr_m, m.dr, m.da, m.pos - m.m, -m.neg]) >= -1e-14
    np.testing.assert_allclose(m.K, m.raw - m.defect, atol=5e-14)
    np.testing.assert_allclose(m.K, m.pos + m.neg, atol=5e-14)
    d = m.dr + 0.25 * m.da
    np.testing.assert_allclose(m.K, m.bar_prime + d, atol=5e-14)

    def it(x):
        return integral(p.w * x, a.t)

    gap = p.weighted_gap - p.initial_gap
    I = it(m.K - m.m)
    gamma = I + gap
    joint = p.JF2 + it(d - m.m)
    direct = p.direct + it(d - m.m)
    ctr = it(m.ctr_K - m.ctr_m) + gap
    raw = it(m.raw - m.mraw) + gap
    np.testing.assert_allclose(gamma, it(m.neg) + it(m.pos - m.m) + gap, atol=5e-14)
    np.testing.assert_allclose(raw - gamma, it(m.defect + m.m - m.mraw), atol=5e-14)
    return {
        "k": a.k,
        "t": a.t,
        "int_J_minus_Q": p.int_Aj - p.Q,
        "JF2": p.JF2,
        "D": it(d),
        "P_m": it(m.m),
        "int_neg": it(m.neg),
        "int_pos_left": it(m.pos - m.m),
        "I_R": I,
        "gap": gap,
        "Gamma": gamma,
        "via_JF2": joint,
        "via_direct": direct,
        "via_storage": p.storage + it(d - m.m),
        "JF2_defect": joint - gamma,
        "bar_defect": direct - gamma,
        "int_transport": it(m.defect),
        "int_abs_transport": it(m.defect_abs),
        "raw_Gamma": raw,
        "raw_P_m": it(m.mraw),
        "ctr_Gamma": ctr,
        "ctr_P_m": it(m.ctr_m),
        "ctr_D": it(m.ctr_d),
        "ctr_defect": it(m.ctr_K - m.ctr_d - m.bar_prime),
    }


if __name__ == "__main__":
    d = Path(sys.argv[1])
    for tag in ("main", "half"):
        a = read(d / (tag + ".csv.jet"))
        m = read(d / (tag + ".material.csv"))
        p = read(d / (tag + "_prefixes.csv.gz"))
        out = reconcile(a, m, p)
        save(d / (tag + "_residual.csv.gz"), out)
        print(tag, "Gamma_h", out["Gamma"][-1], "via JF2", out["via_JF2"][-1])
