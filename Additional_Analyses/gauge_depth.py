import numpy as np
import pandas as pd

from peak_bounds import DATA, HERE, read

MODELS = {'M0': 'Frozen', 'M1': 'Updated'}
TESTS = ('M1', 'M3', 'M7', 'M9', 'M10')


def peak_index(values):
    assert np.isfinite(values).all() and np.count_nonzero(values == values.max()) == 1
    return values.argmax()


def locations():
    data = read(DATA / 'results/midas/moment_predictions_oriented.csv')
    data = data[(data.variant == 'primary') & (data.z_up_m < 0)]
    lengths = read(DATA / 'reference/midas_transfer/metadata.csv').set_index('test_id').L_m
    ref = read(DATA / 'Coupling/gauge_peaks.csv').query("variant == 'primary'")
    ref = ref.set_index(['test', 'target_index', 'model'])
    assert ref.index.is_unique
    for test in TESTS:
        length = lengths[test]
        records = data[data.test_id == test]
        assert sorted(records.target_index.unique()) == list(range(1, 10))
        for target, group in records.groupby('target_index'):
            assert group.H_N.nunique() == 1 and (group.status == 'ok').all()
            table = group.pivot(index='z_up_m', columns='model',
                                values=['observed_M_Nm_oriented', 'predicted_M_Nm'])
            assert table['observed_M_Nm_oriented'].M0.equals(table['observed_M_Nm_oriented'].M1)
            z = -table.index.to_numpy()
            observed = abs(table['observed_M_Nm_oriented'].M0.to_numpy())
            i = peak_index(observed)
            j = np.argsort(-observed)[1]
            first, second = observed[i], observed[j]
            assert first > second > 0
            tie = (first - second) / (first + second)
            np.testing.assert_allclose((1 - tie) * first, (1 + tie) * second, rtol=1e-13)
            gains = np.ones(len(z))
            if test == 'M3':
                for depth, gain in [(0.90, 0.998), (1.35, 1.002)]:
                    mask = np.isclose(z, depth, atol=1e-10, rtol=0)
                    assert mask.sum() == 1
                    gains[mask] = gain
            changed = peak_index(gains * observed)
            for code, name in MODELS.items():
                predicted = abs(table['predicted_M_Nm'][code].to_numpy())
                k = peak_index(predicted)
                stored = ref.loc[(test, target, code)]
                np.testing.assert_allclose([z[i], z[k], first, predicted[k]],
                                           [stored.observed_depth_m, stored.predicted_depth_m,
                                            stored.observed_peak_Nm, stored.predicted_peak_Nm],
                                           rtol=1e-12)
                assert (i == k) == stored.same_gauge
                distance = abs(z[i] - z[k])
                shifted = abs(z[changed] - z[k])
                yield dict(test=test, target_index=target, model=name, H_N=group.H_N.iloc[0],
                           L_m=length, measured_depth_m=z[i], runner_depth_m=z[j],
                           predicted_depth_m=z[k], measured_over_L=z[i] / length,
                           predicted_over_L=z[k] / length, largest_kNm=first / 1000,
                           second_kNm=second / 1000, tie_gain_pct=100 * tie,
                           depth_error_m=distance, depth_error_over_L=distance / length,
                           match=i == k, scaled_depth_m=z[changed], scaled_match=changed == k,
                           scaled_depth_error_m=shifted, scaled_error_over_L=shifted / length)


def summaries(frame):
    for test in [*TESTS, 'All']:
        block = frame if test == 'All' else frame[frame.test == test]
        for model, rows in block.groupby('model'):
            yield dict(test=test, model=model, targets=len(rows), hits=rows.match.sum(),
                       mean_distance_m=rows.depth_error_m.mean(),
                       mean_distance_over_L=rows.depth_error_over_L.mean(),
                       tie_le_0p2pct=(rows.tie_gain_pct <= 0.2).sum(),
                       tie_le_0p5pct=(rows.tie_gain_pct <= 0.5).sum(),
                       scaled_hits=rows.scaled_match.sum(),
                       scaled_mean_distance_m=rows.scaled_depth_error_m.mean(),
                       scaled_mean_distance_over_L=rows.scaled_error_over_L.mean())


if __name__ == '__main__':
    detail = pd.DataFrame(locations())
    detail.to_csv(HERE / 'gauge_depth.csv', index=False)
    pd.DataFrame(summaries(detail)).to_csv(HERE / 'gauge_depth_summary.csv', index=False)
