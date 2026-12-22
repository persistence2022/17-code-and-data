from threshold_states import HERE, mesh_cases, responses
from ranking import estimates, read

import pandas as pd


def selected_load(path):
    grid = read(HERE / 'threshold.csv')
    pair = grid[(grid.path_id == path) & (grid.peak == 'gauss') &
                (grid.elements == 40) & (grid.levels == 10) &
                grid.load_fraction.isin([.484, .485])].sort_values('load_fraction')
    left, right = pair.load_fraction
    y0, y1 = (pair.psi_full + pair.psi_four) / 2 - 1
    assert y0 < 0 < y1
    return round(left - (right - left) * y0 / (y1 - y0), 6)


def main():
    key = 'S3_G2_H2_D1'
    fraction = selected_load(key)
    path = next(r for r in mesh_cases(HERE.parent / 'Computation') if r['path_id'] == key)
    row = dict(path, load_fraction=fraction,
               H_N=float(path['H_N']) * fraction / float(path['load_fraction']))
    states = pd.DataFrame(responses((row, 40, levels, tol))
                          for levels, tol in [(10, 1e-7), (40, 1e-8)])
    assert (states.max_final_residual < states.tolerance).all()
    target = HERE / 'interpolated_states.csv'
    states.to_csv(target, index=False)
    detail = pd.DataFrame(estimates(target, None))
    detail.to_csv(HERE / 'interpolated.csv', index=False)


if __name__ == '__main__':
    main()

