from itertools import permutations
from pathlib import Path

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "Computation"
CHANNELS = ("p", "m", "Hb", "Mb")
COLUMNS = {
    "displacement": "v",
    "rotation": "t",
    "fixed_moment": "F",
    "max_moment": "M",
}
FREE = np.array([i for i in range(16) if i % 4 in (1, 2)])


def matrix():
    coeff = np.zeros((4, 16), dtype=int)
    for order in permutations(range(4)):
        index = 0
        for j in order:
            coeff[j, index] -= 1
            index += 1 << j
            coeff[j, index] += 1
    return coeff / 24


def radius(phi, coeff):
    j = np.argmax(abs(phi))
    options = []
    for k in range(4):
        if k == j:
            continue
        for sign, branch in ((-1, "difference"), (1, "sum")):
            row = coeff[j] + sign * coeff[k]
            assert abs(row.sum()) < 1e-14
            slope = row[row > 0].sum()
            options.append((abs(phi[j] + sign * phi[k]) / slope, CHANNELS[k], branch))
    return min(options)


def main():
    vertices = pd.read_csv(DATA / "results/mechanism/formal/vertex_responses.csv",
                           float_precision="round_trip")
    changes = pd.read_csv(DATA / "Coupling/shared_states.csv", float_precision="round_trip")
    cases = pd.read_csv(DATA / "Coupling/cases.csv", float_precision="round_trip").set_index("path")
    coeff = matrix()
    results = []
    for key, subset in cases[cases.soil > 1].iterrows():
        replacement = changes.loc[changes.path_id == key].set_index("mask").sort_index()
        assert np.array_equal(replacement.index, FREE)
        rows = vertices.loc[vertices.path_id == key]
        for quantity, code in COLUMNS.items():
            field = rows.loc[rows.quantity == quantity].set_index("mask").sort_index()
            assert np.array_equal(field.index, np.arange(16))
            a = field.response.to_numpy()
            b = a.copy()
            b[FREE] = replacement[quantity].to_numpy()
            phi = coeff @ (a - a[0])
            psi = coeff @ (b - b[0])
            first = CHANNELS[np.argmax(abs(phi))]
            last = CHANNELS[np.argmax(abs(psi))]
            full = radius(phi, coeff)[0]
            fixed, rival, branch = radius(phi, coeff[:, FREE])
            omega = np.ptp(b - a)
            assert first == subset[f"A_{code}_leader"]
            assert last == subset[f"B_{code}_leader"]
            assert np.isclose(full, subset[f"{code}_tau_A"], rtol=1e-8, atol=0)
            assert np.isclose(omega / full, subset[f"{code}_omega_B_over_tau_A"],
                              rtol=1e-8, atol=0)
            assert fixed >= full * (1 - 1e-12)
            assert first == last or omega >= fixed
            results.append(dict(path_id=key, quantity=quantity, unit=field.unit.iloc[0],
                                load_fraction=subset.load, leader_A=first, leader_B=last,
                                omega=omega, tau_full=full, tau_fixed=fixed,
                                fixed_rival=rival, fixed_branch=branch,
                                omega_over_tau_fixed=omega / fixed,
                                certified_full=int(omega < full),
                                certified_fixed=int(omega < fixed), switched=int(first != last)))
    pd.DataFrame(results).to_csv(HERE / "coupling_bounds.csv", index=False)


if __name__ == "__main__":
    main()

