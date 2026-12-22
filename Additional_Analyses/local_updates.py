import numpy as np
import pandas as pd

from peak_bounds import CHANNELS, DATA, FREE, HERE, allocations, read

QUANTITIES = ('displacement', 'rotation', 'fixed_moment', 'max_moment')
SINGLES = np.array([1, 2, 4, 8])


def updates():
    states = read(DATA / 'results/mechanism/formal/vertex_responses.csv')
    paths = read(DATA / 'results/core/formal/path_states.csv')
    displacements = paths[paths.quantity == 'displacement'].copy()
    displacements['ratio'] = abs(displacements.response / displacements.D_actual_m)
    path_max = displacements.groupby('path_id').ratio.max()
    changes = read(DATA / 'Coupling/shared_states.csv')
    for key, block in states.groupby('path_id'):
        meta = block.iloc[0]
        a = block.pivot(index='mask', columns='quantity', values='response')
        assert np.array_equal(a.index, np.arange(16))
        b = a.copy()
        if meta.soil_id > 1:
            mixed = changes[changes.path_id == key].set_index('mask').sort_index()
            assert np.array_equal(mixed.index, FREE)
            b.loc[FREE, :] = mixed.loc[FREE, a.columns]
        vmax = max(path_max[key], a.displacement.abs().max() / meta.D_actual_m,
                   b.displacement.abs().max() / meta.D_actual_m)
        for q in QUANTITIES:
            x, y = a[q].to_numpy(), b[q].to_numpy()
            assert np.array_equal(x[[0, 3, 15]], y[[0, 3, 15]]) and x[15] != 0
            row = dict(path_id=key, soil_id=meta.soil_id, load_fraction=meta.load_fraction,
                       diameter_step=meta.diameter_step, quantity=q,
                       unit=block.loc[block.quantity == q, 'unit'].iloc[0],
                       max_displacement_ratio=vmax, in_range=int(vmax <= .10),
                       full=x[15], frozen=x[0], joint=x[3],
                       frozen_pct=100 * abs(x[0] / x[15] - 1),
                       joint_pct=100 * abs(x[3] / x[15] - 1))
            for label, values in [('A', x), ('B', y)]:
                phi = allocations(values)
                ranking = abs(phi).argsort()
                first = ranking[-1]
                assert abs(phi[first]) > abs(phi[ranking[-2]])
                residual = 100 * abs(values[SINGLES] / x[15] - 1)
                row.update({f'leader_{label}': CHANNELS[first],
                            f'lead_margin_{label}': abs(phi[first]) - abs(phi[ranking[-2]]),
                            f'm_minus_p_{label}_pp': 100 * (abs(phi[1]) - abs(phi[0])) /
                                                     abs(phi).sum(),
                            f'first_{label}': values[SINGLES[first]],
                            f'first_{label}_pct': residual[first],
                            f'best_{label}': CHANNELS[residual.argmin()],
                            f'best_{label}_pct': residual.min()})
            row['flip'] = int(row['leader_A'] != row['leader_B'])
            row['joint_better'] = int(row['joint_pct'] < min(row['first_A_pct'],
                                                             row['first_B_pct']))
            yield row


def summaries(table):
    for q, output in table.groupby('quantity'):
        sand = output[output.soil_id > 1]
        selected = sand[sand.in_range == 1]
        for label, group in [('all', output), ('sand', sand), ('sand_in_range', selected),
                             ('sand_outside', sand[sand.in_range == 0]),
                             ('sand_flip', sand[sand.flip == 1]),
                             ('sand_flip_in_range', selected[selected.flip == 1])]:
            if group.empty:
                continue
            for method in ['frozen', 'first_A', 'first_B', 'joint']:
                error = group[f'{method}_pct']
                yield dict(quantity=q, group=label, method=method, paths=len(group),
                           flips=group.flip.sum(), joint_better=group.joint_better.sum(),
                           median_pct=error.median(), max_pct=error.max())


if __name__ == '__main__':
    rows = pd.DataFrame(updates())
    assert len(rows) == 54 * len(QUANTITIES)
    rows.to_csv(HERE / 'local_updates.csv', index=False)
    pd.DataFrame(summaries(rows)).to_csv(HERE / 'local_summary.csv', index=False)

