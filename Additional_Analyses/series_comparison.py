from pathlib import Path
import numpy as np
import pandas as pd
from ranking import estimates, summaries

base = Path(__file__).resolve().parent


def compare_series():
    src = base/'diameter_states.csv'
    x = pd.read_csv(src, float_precision='round_trip')
    assert len(x) == 168 and x.path_id.is_unique
    assert np.all(x.max_final_residual < x.tolerance)
    comparison = pd.DataFrame(estimates(src, None))
    geometry = x[['path_id','L_m','h_m','D0_m','D_actual_m','wall','Dr','diameter_step']].copy()
    geometry['max_displacement_ratio'] = x.filter(regex=r'^head_\d\d$').abs().max(axis=1)/x.D_actual_m
    for key in ['head','gauss','element']:
        q = x[[f'{key}_{i:02}' for i in range(32)]].to_numpy()
        for label,idx in [('frozen',0),('joint',19)]:
            geometry[key+'_'+label+'_pct'] = 100*abs(q[:, idx]/q[:, 31]-1)
    out = comparison.merge(geometry, on='path_id', validate='many_to_one')
    assert len(out)==336
    out.to_csv(base/'diameter_ranking.csv', index=False)
    pd.DataFrame(summaries(out)).to_csv(base/'diameter_summary.csv', index=False)


if __name__ == '__main__':
    compare_series()

