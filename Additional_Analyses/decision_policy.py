from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
KEY = ['design', 'path_id', 'load_fraction', 'elements', 'levels', 'tolerance']


def evaluate(name, data, radius):
    assert not data.duplicated([*KEY, 'peak']).any()
    assert np.isfinite(data[['psi_full', 'psi_four']]).all().all()
    assert ((data.psi_full > 1) == data.flip).all()
    trigger = abs(data.psi_four - 1) <= radius
    wrong = (data.psi_four > 1) != data.flip
    error = abs(data.psi_four - data.psi_full)
    table = data[KEY].assign(trigger=trigger, wrong=wrong, exceeds=error > radius)
    groups = table.groupby(KEY, dropna=False)
    shared = groups.trigger.transform('any')
    events = groups[['trigger', 'wrong', 'exceeds']].any()
    cases = len(events)
    selected = events.trigger.sum()
    histories = 4 * (cases + selected)
    return dict(series=name, archive_radius=radius, outputs=len(data),
                four_errors=wrong.sum(), max_abs_error=error.max(),
                above_radius=(error > radius).sum(), triggered_outputs=trigger.sum(),
                remaining_errors=(wrong & ~trigger).sum(), cases=cases,
                cases_above_radius=events.exceeds.sum(), triggered_cases=selected,
                shared_outputs=shared.sum(), shared_remaining_errors=(wrong & ~shared).sum(),
                shared_remaining_error_cases=(events.wrong & ~events.trigger).sum(),
                extra_histories=histories, full_extra_histories=8 * cases,
                mean_extra_per_case=histories / cases)


def main():
    tables = {name: pd.read_csv(HERE / f'{name}.csv', float_precision='round_trip')
              for name in ('archive', 'threshold', 'diameter_ranking', 'interpolated')}
    tables['threshold'] = tables['threshold'].query('levels == 10')
    archive = tables['archive']
    radius = abs(archive.psi_four - archive.psi_full).max()
    pd.DataFrame(evaluate(name, data, radius) for name, data in tables.items()).to_csv(
        HERE / 'decision_policy.csv', index=False)


if __name__ == '__main__':
    main()

