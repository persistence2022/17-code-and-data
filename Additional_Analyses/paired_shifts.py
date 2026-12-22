from itertools import permutations

import numpy as np
import pandas as pd

from peak_bounds import DATA, HERE, read

R = ('R00', 'R10', 'R01', 'R11')
METHODS = ('psi_full', *R, 'four', 'direct')
HISTORY = ['design', 'path_id', 'load_fraction', 'elements', 'levels', 'tolerance']


def allocations(q, masks):
    result = np.zeros((len(q), 4))
    for order in permutations(range(4)):
        cur = 0
        for k in order:
            nxt = cur | masks[k]
            result[:, k] += q[:, nxt] - q[:, cur]
            cur = nxt
    return result / 24


def paired_shifts(source, peak, archive):
    if source == 'primary':
        meta = archive.loc[archive.design == source, HISTORY[1:]]
        frame = read(DATA / 'Coupling/sand_extension.csv').merge(
            meta, on='path_id', validate='one_to_one')
        prefix = 'M_mask'
    else:
        frame = read(HERE / (source + '.csv'))
        prefix = peak + '_'
    q = frame[[f'{prefix}{i:02d}' for i in range(32)]].to_numpy()
    assert np.isfinite(q).all() and (q[:, 31] > 0).all()
    a = allocations(q, [1, 18, 4, 8])
    b = allocations(q, [17, 2, 4, 8])
    da, db = a[:, 0] - a[:, 1], b[:, 0] - b[:, 1]
    sa, sb = a[:, :2].sum(axis=1), b[:, :2].sum(axis=1)
    assert (sa * sb > 0).all() and (da != 0).all() and (db != 0).all()
    assert all((abs(x[:, :2]).max(axis=1) > abs(x[:, 2:]).max(axis=1)).all() for x in [a, b])
    flip = abs(a).argmax(axis=1) != abs(b).argmax(axis=1)
    psi = 1 - db / da
    assert np.array_equal(flip, psi > 1)
    m = np.arange(16)
    eps = q[:, m + 16 * (m % 2)] - q[:, m + 16 * ((m // 2) % 2)]
    sum_four = sa + (eps[:, 1] + eps[:, 2] - eps[:, 13] - eps[:, 14]) / 6
    delta = eps[:, 1::4] - eps[:, 2::4]
    full = (delta @ np.array([2, 1, 1, 2])) / 6
    diagonal = (delta[:, 0] + delta[:, 3]) / 2
    mixed = delta[:, 3] - delta[:, 1] - delta[:, 2] + delta[:, 0]
    for err in [sb - sum_four, full - diagonal + mixed / 6, full - db + da]:
        assert np.max(abs(err)) < 1e-5
    scale = abs(a).sum(axis=1)
    ids = frame[['path_id', 'load_fraction', 'elements', 'levels', 'tolerance']].copy()
    ids = ids.assign(design=source, peak=peak, psi_full=psi, flip=flip,
                     dA_Nm=da, dB_Nm=db, delta_d_Nm=full, abs_d_A_Nm=abs(da),
                     abs_delta_d_Nm=abs(full), sum_abs_A_Nm=scale,
                     abs_d_A_pct=100 * abs(da) / scale, abs_delta_d_pct=100 * abs(full) / scale,
                     mixed_Nm=mixed, sA_Nm=sa, sB_Nm=sb, sB_four_Nm=sum_four,
                     sB_error_Nm=sum_four - sb)
    for j, method in enumerate(R):
        ids[method] = -delta[:, j] / da
    ids['four'] = -diagonal / da
    base = np.array([0, 4, 8, 12])
    U = q[:, base + 1] - q[:, base + 18]
    G = q[:, base + 17] - q[:, base + 2]
    weights = np.array([2, 1, 1, 2]) / 6
    np.testing.assert_allclose(U @ weights, da, atol=1e-6, rtol=0)
    np.testing.assert_allclose(G @ weights, db, atol=1e-6, rtol=0)
    np.testing.assert_allclose(G - U, delta, atol=1e-6, rtol=0)
    direct = (G[:, 0] + G[:, 3]) / 2
    mixed_g = G[:, 3] - G[:, 1] - G[:, 2] + G[:, 0]
    np.testing.assert_allclose(direct - db, mixed_g / 6, atol=1e-6, rtol=0)
    np.testing.assert_allclose(da + diagonal - direct, da - (U[:, 0] + U[:, 3]) / 2,
                               atol=1e-6, rtol=0)
    ids['direct'] = 1 - direct / da
    ids['dB_direct_Nm'] = direct
    ids['mixed_G_Nm'] = mixed_g
    for j, key in enumerate(('00', '10', '01', '11')):
        ids['U' + key + '_Nm'] = U[:, j]
        ids['G' + key + '_Nm'] = G[:, j]
    ids['peak_Nm'] = q[:, 31]
    ids['B_gap_pct_of_peak'] = 100 * abs(abs(b[:, 0]) - abs(b[:, 1])) / q[:, 31]
    rows = np.arange(len(q))
    for label, phi, masks in [('A', a, [1, 18, 4, 8]), ('B', b, [17, 2, 4, 8])]:
        selected = np.array(masks)[abs(phi).argmax(axis=1)]
        ids[f'first_{label}_mask'] = selected
        ids[f'first_{label}_pct'] = 100 * abs(q[rows, selected] / q[:, 31] - 1)
    ids['joint_pct'] = 100 * abs(q[:, 19] / q[:, 31] - 1)
    ids['joint_better'] = (ids.joint_pct < ids.first_A_pct) & (ids.joint_pct < ids.first_B_pct)
    return ids


def strategies(series):
    archive = series['initial']
    for method in METHODS[1:]:
        radius = abs(archive[method] - archive.psi_full).max()
        cost = 2 if method in R else 4
        for name, frame in series.items():
            assert not frame.duplicated([*HISTORY, 'peak']).any()
            wrong = (frame[method] > 1) != frame.flip.astype(bool)
            trigger = abs(frame[method] - 1) <= radius
            shared = frame.assign(trigger=trigger).groupby(HISTORY).trigger.transform('any')
            count = frame[HISTORY].drop_duplicates().shape[0]
            selected = frame.loc[shared, HISTORY].drop_duplicates().shape[0]
            error = abs(frame[method] - frame.psi_full)
            extra = count * cost + selected * (8 - cost)
            yield dict(series=name, method=method, radius=radius, n_output=len(frame),
                       miss_n=wrong.sum(), median_abs_error=error.median(),
                       max_abs_error=error.max(), above_radius=(error > radius).sum(),
                       groups=count, triggered=selected, remaining_miss=(wrong & ~shared).sum(),
                       extra=extra, total=16 * count + extra, full_total=24 * count, flips=frame.flip.sum())


def brackets(series):
    curves = series.assign(curve=series.path_id.str.rsplit('_', n=1).str[0])
    for (curve, peak), group in curves.groupby(['curve', 'peak']):
        f = group.sort_values('load_fraction')
        x = f.load_fraction.to_numpy()
        assert len(x) == 21 and np.all(np.diff(x) > 0)
        for key in METHODS:
            y = f[key].to_numpy()
            hits = np.flatnonzero((y[1:] > 1) & (y[:-1] <= 1))
            if key == 'psi_full':
                assert len(hits) == 1 and np.count_nonzero(np.diff(y > 1)) == 1
            low = high = value = np.nan
            if len(hits):
                i = hits[0]
                low, high = x[i:i + 2]
                value = low + (high - low) * (1 - y[i]) / (y[i + 1] - y[i])
            if key == 'psi_full':
                full_crossing = value
            yield dict(curve=curve, peak=peak, method=key, lower=low, upper=high,
                       first_linear=value, abs_diff_from_full_linear=abs(value - full_crossing),
                       n_crossings=len(hits))


def mesh_change(f):
    key = ['path_id', 'load_fraction', 'peak']
    cols = key + ['psi_full', 'four', 'flip']
    paired = f.loc[f.elements == 80, cols].merge(f.loc[f.elements == 160, cols],
               on=key, suffixes=('_80', '_160'), validate='one_to_one')
    assert len(paired) == 60
    paired['delta_mesh'] = abs(paired.psi_full_80 - paired.psi_full_160)
    paired['delta_four'] = abs(paired.psi_full_80 - paired.four_80)
    paired['diff'] = paired.flip_80 != paired.flip_160
    return paired


def contrasts(frame):
    number = frame.path_id.str[1].astype(int)
    data = frame.assign(curve=frame.path_id.str.rsplit('_', n=1).str[0],
                        geometry=(number - 1) // 2 + 1, dense=number % 2 == 0,
                        minus=frame.path_id.str.contains('_minus_'))
    result = []
    for contrast, fixed in [('minus', 'dense'), ('dense', 'minus')]:
        key = ['peak', 'load_fraction', 'geometry', fixed]
        left = data[data[contrast]].set_index(key)
        right = data[~data[contrast]].set_index(key)
        assert left.index.is_unique and right.index.is_unique
        assert set(left.index) == set(right.index) and len(left) == 168
        out = pd.DataFrame(dict(contrast=contrast, curve_1=left.curve, curve_0=right.curve,
                                gap_diff_pp=left.abs_d_A_pct - right.abs_d_A_pct,
                                shift_diff_pp=left.abs_delta_d_pct - right.abs_delta_d_pct,
                                psi_diff=left.psi_full - right.psi_full))
        result.append(out.reset_index().drop(columns=fixed))
    return pd.concat(result, ignore_index=True)


def main():
    archive = read(HERE / 'archive.csv')
    studies = ['threshold_states', 'diameter_states', 'interpolated_states']

    def combine(sources):
        return pd.concat([paired_shifts(source, peak, archive) for source in sources
                          for peak in (['gauss'] if source == 'primary' else ['gauss', 'element'])],
                         ignore_index=True)

    initial = combine(['primary', 'factorial', 'mesh'])
    raw = combine(studies)
    assert len(initial) == 172 and len(raw) == 528
    check = initial.merge(archive, on=HISTORY + ['peak'], suffixes=('', '_archive'),
                          validate='one_to_one')
    assert len(check) == len(initial) == len(archive)
    np.testing.assert_allclose(check.psi_full, check.psi_full_archive, atol=1e-10, rtol=0)
    np.testing.assert_allclose(check.four, check.psi_four, atol=1e-10, rtol=0)
    assert (check.flip == check.flip_archive).all()
    raw.loc[:, :'four'].to_csv(HERE / 'rank_detail.csv', index=False)
    targeted = raw[(raw.design == 'threshold_states') & (raw.levels == 10)]
    diameter = raw[raw.design == 'diameter_states']
    special = raw[raw.design == 'interpolated_states']
    repeat = raw[(raw.design == 'threshold_states') & (raw.levels == 40)]
    groups = dict(initial=initial, targeted=targeted, diameter=diameter, special=special,
                  repeat=repeat)
    comparison = pd.concat([frame.assign(series=key) for key, frame in groups.items()],
                           ignore_index=True)
    assert len(comparison) == 700
    fields = ['series', *HISTORY, 'peak', 'flip', *METHODS, 'dA_Nm', 'dB_Nm', 'sB_error_Nm']
    comparison[fields + list(comparison.loc[:, 'dB_direct_Nm':'joint_better'])].to_csv(
        HERE / 'peak_comparison.csv', index=False)
    pd.DataFrame(strategies(groups)).to_csv(HERE / 'strategy.csv', index=False)
    pd.DataFrame(brackets(diameter)).to_csv(HERE / 'brackets.csv', index=False)
    contrasts(diameter).to_csv(HERE / 'paired_curves.csv', index=False)
    mesh_change(targeted).to_csv(HERE / 'mesh_ranking.csv', index=False)


if __name__ == '__main__':
    main()
