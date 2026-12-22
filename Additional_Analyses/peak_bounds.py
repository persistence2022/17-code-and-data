from math import factorial
from pathlib import Path

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "Computation"
CHANNELS = ("p", "m", "Hb", "Mb")
FREE = np.array([1, 2, 5, 6, 9, 10, 13, 14])


def read(path):
    return pd.read_csv(path, float_precision="round_trip")


def allocations(y):
    phi = np.zeros(4)
    for j in range(4):
        for s in range(16):
            if s & (1 << j):
                continue
            n = s.bit_count()
            weight = factorial(n) * factorial(3 - n) / 24
            phi[j] += weight * (y[s + (1 << j)] - y[s])
    return phi


def thresholds(phi):
    j = np.argmax(abs(phi))
    full, fixed = [], []
    for k in range(4):
        if k == j:
            continue
        distributed = int(j < 2) + int(k < 2)
        minus, plus = ((1/3, 1/3), (1/2, 1/2), (1, 1/3))[distributed]
        diff, total = abs(phi[j] - phi[k]), abs(phi[j] + phi[k])
        full.extend([(diff, CHANNELS[k], "difference"), (0.75 * total, CHANNELS[k], "sum")])
        fixed.extend([(diff / minus, CHANNELS[k], "difference"),
                      (total / plus, CHANNELS[k], "sum")])
    return min(full), min(fixed)


def evaluate(series, path, peak, elements, load, a, b):
    pa, pb = allocations(a), allocations(b)
    leader_a = CHANNELS[np.argmax(abs(pa))]
    leader_b = CHANNELS[np.argmax(abs(pb))]
    (full, k, branch), (fixed, r, side) = thresholds(pa)
    error = b - a
    assert np.count_nonzero(np.delete(error, FREE)) == 0
    omega = np.ptp(error)
    shift = np.dot([1/3, 1/6, 1/6, 1/3], error[1::4] - error[2::4])
    gap_a, gap_b = pa[0] - pa[1], pb[0] - pb[1]
    assert np.isclose(gap_b - gap_a, shift, rtol=1e-10, atol=1e-7)
    assert abs(shift) <= omega * (1 + 1e-12)
    assert leader_a == leader_b or omega >= fixed
    return dict(series=series, path_id=path, peak=peak, elements=elements,
                load_fraction=load, leader_A=leader_a, leader_B=leader_b,
                gap_p_minus_m_A_Nm=gap_a, gap_p_minus_m_B_Nm=gap_b,
                signed_shift_Nm=shift, omega_Nm=omega, shift_fraction=abs(shift) / omega,
                tau_full_Nm=full, tau_fixed_Nm=fixed,
                full_rival=k, full_branch=branch, fixed_rival=r, fixed_branch=side,
                certified_full=int(omega < full), certified_fixed=int(omega < fixed),
                switched=int(leader_a != leader_b))


def primary():
    vertices = read(DATA / "results/mechanism/formal/vertex_responses.csv")
    changes = read(DATA / "Coupling/shared_states.csv")
    sample = vertices[(vertices.soil_id > 1) & (vertices.quantity == "max_moment")]
    for key, case in sample.groupby("path_id"):
        replacements = changes[changes.path_id == key].sort_values("mask")
        assert np.array_equal(replacements["mask"], FREE)
        assert np.array_equal(case["mask"].sort_values(), np.arange(16))
        a = case.sort_values("mask").response.to_numpy()
        b = a.copy()
        b[FREE] = replacements.max_moment.to_numpy()
        yield evaluate("primary", key, "sampled", 40, case.load_fraction.iloc[0], a, b)


def separate(name):
    mask = np.arange(16)
    index_a = mask + 16 * ((mask >> 1) & 1)
    index_b = mask + 16 * (mask & 1)
    for case in read(HERE / (name + ".csv")).itertuples():
        for prefix, peak in (("gauss", "sampled"), ("element", "elementwise")):
            values = np.array([getattr(case, f"{prefix}_{i:02d}") for i in range(32)])
            yield evaluate(name, case.path_id, peak, case.elements, case.load_fraction,
                           values[index_a], values[index_b])


if __name__ == "__main__":
    results = [*primary(), *separate("mesh"), *separate("factorial")]
    pd.DataFrame(results).to_csv(HERE / "peak_bounds.csv", index=False)
