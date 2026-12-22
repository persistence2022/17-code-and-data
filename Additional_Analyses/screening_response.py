from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
MODEL = HERE.parent / 'Computation'
SOURCE = MODEL / 'reference/midas_transfer'


def read(file):
    return pd.read_csv(file, float_precision='round_trip')


def first_crossing(x, y):
    x, y = np.asarray(x), np.asarray(y)
    assert np.isfinite(x).all() and np.isfinite(y).all()
    hits = np.flatnonzero((y[1:] >= 1) & (y[:-1] < 1))
    if y[0] >= 1 or not len(hits):
        return np.nan
    j = hits[0]
    return x[j] + (x[j + 1] - x[j]) * (1 - y[j]) / (y[j + 1] - y[j])


def nrmse(observed, predicted):
    assert np.isfinite(observed).all() and np.isfinite(predicted).all()
    return 100 * np.sqrt(np.mean((predicted - observed)**2)) / abs(observed).max()


def utilisation(v, theta):
    return np.maximum(abs(v) / .2, abs(theta) / np.deg2rad(.5))


def comparison():
    decisions = read(MODEL / 'h3/results/physical/physical_decisions.csv')
    observations = read(SOURCE / 'complete_source_timeseries.csv')
    meta = read(SOURCE / 'metadata.csv').set_index('test_id')
    adequacy = read(MODEL / 'results/midas/test_adequacy.csv').set_index('test_id')
    peak = read(SOURCE / 'loading_intervals.csv').set_index('test_id').initial_peak_H_N
    for (test, model), targets in decisions.query("criterion == 'joint'").groupby(['test_id', 'model']):
        f = targets.sort_values('target_index')
        assert len(f) == 9 and f.target_index.is_unique
        g = observations[(observations.test_id == test) &
                         observations.initial_loading_segment].sort_values('source_row')
        spec = meta.loc[test]
        n = spec.g_level
        area = np.pi / 4 * (spec.D_m**2 - (spec.D_m - 2 * spec.t_m)**2)
        ks = .50 * spec.E_Pa * area / (2 * 1.30)
        np.testing.assert_allclose(f.GA_N, ks, rtol=1e-12)
        force = g['LoadCell [kN]'] * 1000 * n**2
        np.testing.assert_allclose(force.max(), peak[test], rtol=1e-12)
        v = g['Mudline Displacement [m]'] * n
        theta = -np.deg2rad(g['Mudline Rotation [deg]']) + force / ks
        observed = first_crossing(force / peak[test], utilisation(v, theta))
        assert np.isfinite(observed)
        n_available = f.prediction_available.sum()
        assert n_available in (0, 9)
        predicted = ev = et = np.nan
        if n_available == 9:
            values = utilisation(f.predicted_v0_m, f.predicted_section_theta_rad)
            np.testing.assert_allclose(values, f.predicted_utilisation, rtol=1e-12)
            predicted = first_crossing(f.H_N / peak[test], values)
            ev = nrmse(f.observed_v0_m, f.predicted_v0_m)
            et = nrmse(f.observed_section_theta_rad, f.predicted_section_theta_rad)
        yield dict(test=test, model=model, N=n, diameter=spec.D_m,
                   published_domain=adequacy.at[test, 'published_calibration_domain'],
                   paired=n_available, false_accept=f.false_accept.sum(),
                   false_reject=f.false_reject.sum(), v0_NRMSE_pct=ev, theta_NRMSE_pct=et,
                   max_LVDT_updated_pct=adequacy.at[test, 'max_two_channel_NRMSE_pct'],
                   first_observed=observed, first_predicted=predicted,
                   crossing_bias_pct=100 * (predicted / observed - 1))


if __name__ == '__main__':
    pd.DataFrame(comparison()).to_csv(HERE / 'physical.csv', index=False)
