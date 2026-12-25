"""The model has at most one steady state (docs/ONE_STEADY_STATE.md)."""

import numpy as np
from scipy.optimize import brentq

from fa_metabolism_bistability.model import default_parameters, rates, rhs


def along(s3, p):
    """S1, S2, S4 and the fatty-acid balance at a given S3, from the other balances; None where they have no solution."""
    r = rates(np.array([0.0, 0.0, s3, 0.0]), p)
    g = lambda s4: p["k3"] + r["r3"] - p["V5"] * s4 / (p["Km5"] + s4) - p["gamma"] * s4
    s4 = brentq(g, 0.0, (p["k3"] + r["r3"]) / p["gamma"] + 1.0, xtol=1e-14)
    s1 = (p["k1"] + p["k2"] + p["k3"] - p["beta"] * s3 - p["gamma"] * s4) / p["alpha"]
    if s1 < 0:
        return None
    r1 = rates(np.array([s1, 0.0, s3, s4]), p)["r1"]
    if r1 >= p["V2"]:
        return None
    s2 = p["Km2"] * r1 / (p["V2"] - r1)
    return s1, s2, s4, rhs(0.0, np.array([s1, s2, s3, s4]), p)[2]


def test_fatty_acid_balance_falls_and_crosses_zero_at_most_once():
    rng = np.random.default_rng(1)
    names, found = list(default_parameters()), 0
    for _ in range(300):
        p = dict(zip(names, 10 ** rng.uniform(-2, 2, len(names))))
        top = (p["k1"] + p["k2"] + p["k3"]) / p["beta"]
        points = [x for x in (along(s, p) for s in top * np.geomspace(1e-7, 1, 120)) if x]
        if len(points) < 2:
            continue
        s1, s2, s4, balance = np.array(points).T
        tiny = 1e-9 * (1 + np.abs(np.array(points)).max(axis=0))
        assert np.all(np.diff(s1) <= tiny[0])
        assert np.all(np.diff(s2) <= tiny[1])
        assert np.all(np.diff(s4) >= -tiny[2])
        assert np.all(np.diff(balance) <= tiny[3])
        crossings = int(np.sum(np.diff(np.sign(balance)) != 0))
        assert crossings <= 1
        found += crossings
    assert found > 100


def test_default_parameters_settle_at_the_same_state_from_far_starts():
    from scipy.integrate import solve_ivp

    p = default_parameters()
    ends = [
        solve_ivp(rhs, (0, 2000), y0, args=(p,), method="LSODA", rtol=1e-10, atol=1e-12).y[:, -1]
        for y0 in ([0, 0, 0, 0], [50, 0, 0, 50], [0, 50, 50, 0], [100, 100, 100, 100])
    ]
    assert np.allclose(ends, ends[0], atol=1e-6)
