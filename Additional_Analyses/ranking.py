import numpy as np
import pandas as pd

from peak_bounds import CHANNELS, DATA, HERE, allocations, read, thresholds

MASK = np.arange(16)
A = MASK + 16 * ((MASK >> 1) & 1)
B = MASK + 16 * (MASK & 1)
COST = dict(singleton=1, two=2, four=4, full=8)


def compare(info, x):
    a, b = x[A], x[B]
    pa, pb = map(allocations, (a, b))
    ia, ib = np.argmax(abs(pa)), np.argmax(abs(pb))
    da, db = pa[0] - pa[1], pb[0] - pb[1]
    sa, sb = pa[0] + pa[1], pb[0] + pb[1]
    assert all(max(abs(p[:2])) > max(abs(p[2:])) for p in (pa, pb))
    assert sa * sb > 0 and da != 0 and db != 0
    error = b - a
    omega = np.ptp(error)
    delta = error[1::4] - error[2::4]
    d0, d1, d2, d3 = delta
    mixed = d3 - d1 - d2 + d0
    shifts = dict(singleton=2 * (x[16] - x[0]), two=d0,
                  four=(d0 + d3) / 2, full=(2*d0 + d1 + d2 + 2*d3) / 6)
    psi = {key: -value / da for key, value in shifts.items()}
    flip = int(ia != ib)
    tau = thresholds(pa)[1][0]
    assert np.isclose(db - da, shifts['full'], rtol=1e-10, atol=1e-7)
    assert np.isclose(shifts['full'] - shifts['four'], -mixed / 6,
                      rtol=1e-10, atol=1e-7)
    assert flip == int(psi['full'] > 1)
    assert abs(shifts['full']) <= omega * (1 + 1e-12)
    assert not flip or (omega > abs(da) and omega >= tau)
    result = dict(**info, **{f'psi_{k}': v for k, v in psi.items()},
                  flip=flip, leader_A=CHANNELS[ia], leader_B=CHANNELS[ib],
                  d_A_Nm=da, d_B_Nm=db, s_A_Nm=sa, s_B_Nm=sb,
                  R00_Nm=d0, R10_Nm=d1, R01_Nm=d2, R11_Nm=d3,
                  mixed_Nm=mixed, omega_Nm=omega, tau_fixed_Nm=tau,
                  certified_fixed=int(omega < tau),
                  omega_exceeds_gap=int(omega > abs(da)))
    for key, value in psi.items():
        prediction = int(value > 1)
        result.update({f'shift_{key}_Nm': shifts[key],
                       f'flip_{key}': prediction,
                       f'miss_{key}': int(prediction != flip),
                       f'error_{key}': value - psi['full'],
                       f'extra_{key}': COST[key]})
    return result


def estimates(source, paths):
    table = read(source)
    for row in table.to_dict('records'):
        key = row['path_id']
        study = source.stem
        if study == 'sand_extension':
            study = 'primary'
            n, levels, tol, frac = 40, 40, 1e-9, paths.loc[key]
            peaks = [('gauss', 'M_mask')]
        else:
            n, levels, tol, frac = (row[k] for k in
                                    ('elements', 'levels', 'tolerance', 'load_fraction'))
            peaks = [('gauss', 'gauss_'), ('element', 'element_')]
        if study == 'threshold_states':
            assert row['max_final_residual'] < tol
            study = 'threshold'
        for peak, prefix in peaks:
            x = np.array([row[f'{prefix}{i:02d}'] for i in range(32)])
            info = dict(design=study, path_id=key, elements=n, levels=levels,
                        tolerance=tol, load_fraction=frac, peak=peak)
            yield compare(info, x)


def summaries(table):
    for (design, n, levels, peak), block in table.groupby(
            ['design', 'elements', 'levels', 'peak']):
        for key, cost in COST.items():
            diff = block[f'error_{key}'].abs()
            missed = block[f'miss_{key}'].astype(bool)
            margin = (block.psi_full - 1).abs()
            yield dict(design=design, elements=n, levels=levels, peak=peak,
                       method=key, extra_states=cost, outputs=len(block),
                       flips=block.flip.sum(), misclassified=missed.sum(),
                       false_negative=block.flip[missed].sum(),
                       false_positive=(1-block.flip[missed]).sum(),
                       max_abs_error=diff.max(), median_abs_error=diff.median(),
                       max_margin_at_error=margin[missed].max())


def main():
    source = DATA / 'results/mechanism/formal/vertex_responses.csv'
    paths = read(source).groupby('path_id').load_fraction.first()
    files = [DATA / 'Coupling/sand_extension.csv', HERE / 'factorial.csv', HERE / 'mesh.csv']
    archive = pd.DataFrame(r for source in files for r in estimates(source, paths))
    threshold = pd.DataFrame(estimates(HERE / 'threshold_states.csv', paths))
    assert len(archive) == 172 and len(threshold) == 188
    for name, table in [('archive', archive), ('threshold', threshold)]:
        assert not table.duplicated(['design', 'path_id', 'elements', 'levels',
                                     'load_fraction', 'peak']).any()
        table.to_csv(HERE / f'{name}.csv', index=False)
    pd.DataFrame(summaries(pd.concat([archive, threshold]))).to_csv(
        HERE / 'ranking_summary.csv', index=False)


if __name__ == '__main__':
    main()

