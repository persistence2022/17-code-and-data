from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
MODEL = HERE.parent / 'Computation'


def read(source):
    return pd.read_csv(source, float_precision='round_trip')


def errors(response, reference):
    result = abs(response / reference - 1) * 100
    assert np.isfinite(result).all()
    return result


def subsets(base):
    assert len(base) == 54 and base.index.is_unique
    return [('all', base.index), ('in_range', base.index[base.in_range == 1])]


def methods(local):
    predictions = read(MODEL / 'results/core/formal/prediction_results.csv')
    for quantity, limit in [('max_moment', 0.1), ('displacement', 1.0)]:
        base = local[local.quantity == quantity].set_index('path_id')
        group = predictions[predictions.quantity == quantity]
        series = {name: base[name] for name in ['frozen', 'first_A', 'first_B', 'joint']}
        for method, rows in group.groupby('method'):
            selected = rows.set_index('path_id').loc[base.index]
            np.testing.assert_allclose(selected.reference_response, base.full, rtol=1e-12, atol=0)
            series[method] = selected.prediction
        for method, response in series.items():
            e = errors(response, base.full)
            for subset, idx in subsets(base):
                values = e.loc[idx]
                yield dict(quantity=quantity, subset=subset, method=method, n=len(values),
                           threshold_pct=limit, pass_n=(values <= limit).sum(),
                           median_pct=values.median(), max_pct=values.max(),
                           max_path=values.idxmax())


def fixed():
    for design in ['diameter_states', 'factorial', 'mesh']:
        data = read(HERE / (design + '.csv'))
        for peak in ['gauss', 'element']:
            ref = data[peak + '_31']
            joint = errors(data[peak + '_19'], ref)
            for mask, method in [(0, 'frozen'), (18, 'A_m'), (17, 'B_p'), (19, 'joint')]:
                e = errors(data[f'{peak}_{mask:02d}'], ref)
                yield dict(series=design, peak=peak, method=method, n=len(e),
                           pass_0p1pct=(e <= .1).sum(), max_pct=e.max(),
                           median_pct=e.median(), smaller_than_joint=(e < joint).sum())


def meshes(local):
    base = local[local.quantity == 'max_moment'].set_index('path_id')
    for n in (40, 80, 160):
        data = read(MODEL / f'Order_Sensitivity/Results/Mesh_{n}.csv')
        for peak in ('max_moment_Nm', 'endpoint_moment_Nm'):
            responses = data.pivot(index='path_id', columns='mask', values=peak)
            e = errors(responses[3], responses[15])
            for lab, idx in subsets(base):
                g = e.loc[idx]
                yield dict(elements=n, peak=peak, subset=lab, n=len(g), max_pct=g.max(),
                           path_max=g.idxmax(), pass_0p1pct=(g <= .1).sum())


def resolution():
    pairs = read(HERE / 'peak_resolution.csv')
    assert len(pairs) == 16 and (pairs.path_id == 'S1_G1_H3_D1').all()
    for (tol, n), g in pairs.groupby(['tolerance', 'elements']):
        q = g.set_index('mask')
        assert sorted(q.index) == [3, 15] and g.relative_residual.max() <= tol
        e = errors(q.loc[3, ['max_moment_Nm', 'endpoint_moment_Nm']].astype(float),
                   q.loc[15, ['max_moment_Nm', 'endpoint_moment_Nm']].astype(float))
        yield dict(n=n, tolerance=tol, gauss_pct=e['max_moment_Nm'],
                   end_pct=e['endpoint_moment_Nm'], relative_residual=g.relative_residual.max(),
                   range_both=g.response_range.min())


def main():
    local = read(HERE / 'local_updates.csv')
    pd.DataFrame(methods(local)).to_csv(HERE / 'update_methods.csv', index=False)
    pd.DataFrame(fixed()).to_csv(HERE / 'fixed_updates.csv', index=False)
    pd.DataFrame(meshes(local)).to_csv(HERE / 'mesh_update.csv', index=False)
    pd.DataFrame(resolution()).to_csv(HERE / 'mesh_probe.csv', index=False)


if __name__ == '__main__':
    main()
