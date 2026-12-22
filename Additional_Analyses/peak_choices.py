import numpy as np
import pandas as pd

from peak_bounds import DATA, HERE, read


def first_reversals():
    states = read(HERE / 'diameter_states.csv')
    ranking = read(HERE / 'diameter_ranking.csv')
    keys = ['path_id', 'load_fraction', 'D0_m', 'L_m', 'h_m', 'diameter_step', 'Dr']
    frame = ranking.merge(states[keys + ['H_ref_N', 'H_N']], on=keys, validate='many_to_one')
    assert len(frame) == 2 * len(states) == len(ranking)
    np.testing.assert_allclose(frame.H_N, frame.H_ref_N * frame.load_fraction, rtol=1e-13)
    assert ((frame.psi_full > 1) == frame.flip).all()
    frame['curve'] = frame.path_id.str.rsplit('_', n=1).str[0]
    for (curve, peak), group in frame.groupby(['curve', 'peak']):
        f = group.sort_values('load_fraction')
        assert len(f) == 21 and (np.diff(f.load_fraction) > 0).all()
        assert (f[keys[2:] + ['H_ref_N']].nunique() == 1).all()
        changes = np.diff(f.flip.astype(int))
        assert np.count_nonzero(changes) == 1 and changes.max() == 1
        i = changes.argmax()
        lo, hi = f.iloc[i], f.iloc[i + 1]
        yield dict(curve=curve, peak=peak, L_D0=lo.L_m / lo.D0_m, h_D0=lo.h_m / lo.D0_m,
                   Dr=lo.Dr, step=lo.diameter_step, Href_MN=lo.H_ref_N / 1e6,
                   lo_ratio=lo.load_fraction, hi_ratio=hi.load_fraction,
                   lo_MN=lo.H_N / 1e6, hi_MN=hi.H_N / 1e6,
                   lo_path=lo.path_id, hi_path=hi.path_id, lo_psi=lo.psi_full, hi_psi=hi.psi_full)


def comparisons(frame):
    for (series, design, peak), block in frame.groupby(['series', 'design', 'peak']):
        changed = block[block.flip]
        exceptions = changed.loc[~changed.joint_better, 'path_id']
        yield dict(series=series, design=design, peak=peak, outputs=len(block),
                   gap_below_0p01pct=(block.B_gap_pct_of_peak < 0.01).sum(),
                   flips=len(changed), joint_better_on_flips=changed.joint_better.sum(),
                   other_flips=len(exceptions), other_paths='|'.join(exceptions))


def tolerances():
    local = read(HERE / 'local_updates.csv')
    cases = local.query("quantity == 'max_moment' and soil_id > 1 and flip == 1 and in_range == 1")
    cases = cases.set_index('path_id')
    assert cases.index.is_unique and (cases.max_displacement_ratio <= 0.10).all()
    out = cases[['load_fraction', 'diameter_step', 'max_displacement_ratio', 'full']].copy()
    for name in ('frozen', 'first_A', 'first_B', 'joint'):
        out[name + '_pct'] = 100 * abs(cases[name] / cases.full - 1)
        np.testing.assert_allclose(out[name + '_pct'], cases[name + '_pct'], atol=1e-11, rtol=0)
    methods = read(DATA / 'results/core/formal/prediction_results.csv')
    for method in ('T1', 'FRC1', 'FRC2'):
        subset = methods[(methods.quantity == 'max_moment') & (methods.method == method)]
        selected = subset.set_index('path_id').loc[out.index]
        np.testing.assert_allclose(selected.reference_response, cases.full, rtol=1e-12)
        out[method + '_pct'] = 100 * abs(selected.prediction / cases.full - 1)
    errors = out.filter(regex='_pct$')
    assert np.isfinite(errors).all().all()
    out.rename(columns={'full': 'full_Nm'}).to_csv(HERE / 'peak_tolerance_cases.csv')
    for limit in (0.1, 0.25, 1.0):
        counts = {name.removesuffix('_pct'): (values <= limit).sum()
                  for name, values in errors.items()}
        yield dict(limit_pct=limit, cases=len(cases), **counts)


if __name__ == '__main__':
    brackets = pd.DataFrame(first_reversals())
    reference = read(HERE / 'brackets.csv').query("method == 'psi_full'")
    check = brackets.merge(reference, on=['curve', 'peak'], validate='one_to_one')
    assert len(check) == len(brackets) == len(reference)
    np.testing.assert_array_equal(check[['lo_ratio', 'hi_ratio']], check[['lower', 'upper']])
    brackets.to_csv(HERE / 'load_brackets.csv', index=False)
    data = read(HERE / 'peak_comparison.csv')
    pd.DataFrame(comparisons(data)).to_csv(HERE / 'peak_comparison_summary.csv', index=False)
    pd.DataFrame(tolerances()).to_csv(HERE / 'peak_tolerances.csv', index=False)
