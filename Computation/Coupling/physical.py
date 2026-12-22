from pathlib import Path
import pandas as pd
import numpy as np

dest=Path(__file__).resolve().parent
root=dest.parent
m = pd.read_csv(root/'reference/midas_transfer/metadata.csv')
p = pd.read_csv(root/'results/midas/predictions.csv', float_precision='round_trip')
q = p[p.role == 'geometry_evaluation'].merge(m[['test_id', 'g_level', 'D_m', 'L_m', 't_m', 'h_m', 'E_Pa']], how='left', on='test_id')
q['theta'] = q.H_N / (0.5 * q.E_Pa / 2.6 * np.pi * (q.D_m * q.t_m - q.t_m ** 2)) - np.deg2rad(q.observed_theta_deg)
u0 = np.maximum(abs(q.theta) / np.deg2rad(0.5), abs(q.observed_v0_m) / 0.2)
u1 = np.maximum(abs(q.predicted_section_theta_rad) / np.deg2rad(0.5), abs(q.predicted_v0_m) / 0.2)
q['u0'] = u0
q['u1'] = u1
q['fa'] = (u0 >= 1) & (u1 < 1)
q['fr'] = (u0 < 1) & (u1 >= 1)
q['abstain'] = ~np.isfinite(u1)
q['same_Dmod'] = abs(q.D_m / q.g_level - 0.06) < 1e-08

key=['exponent','test_id','target_index']
assert not q.duplicated(key+['model']).any()
paired=q.groupby(key)['abstain'].transform('sum').eq(0)&q.groupby(key)['model'].transform('nunique').eq(2)
assert q[paired].groupby(['exponent','model']).size().eq(45).all()
groups={'all':q,'paired':q[paired],'different_model_D':q[paired&(~q.same_Dmod)],'paired_in_response':q[paired&(q.observed_response_range==1)]}
cuts=[]
for (exponent,model),g in q[paired].groupby(['exponent','model']):
    for displacement in [0.15,0.175,0.2,0.225,0.25]:
        for angle in [0.375,0.4375,0.5,0.5625,0.625]:
            obs=(abs(g.observed_v0_m)<displacement)&(abs(g.theta)<np.deg2rad(angle))
            pred=(abs(g.predicted_v0_m)<displacement)&(abs(g.predicted_section_theta_rad)<np.deg2rad(angle))
            cuts.append(dict(exponent=exponent,model=model,v_limit_m=displacement,theta_limit_deg=angle,n=len(g),accepted_observed=obs.sum(),fa=(~obs&pred).sum(),fr=(obs&~pred).sum()))
pd.DataFrame(cuts).to_csv(dest/'independent_limits.csv',index=False)
frames=[]
for label, rows in groups.items():
    summary=rows.groupby(['exponent','model']).agg(n=('test_id','size'),fa=('fa','sum'),fr=('fr','sum'),abstain=('abstain','sum')).reset_index()
    summary['subset']=label
    frames.append(summary)
pd.concat(frames).to_csv(dest/'exponent_screening.csv',index=False)
e = []
for (a, t, b, model), s in q[q.test_id != 'M2'].groupby(['exponent', 'test_id', 'batch', 'model']):
    d = {'a': a, 't': t, 'b': b, 'model': model}
    for v in ['lvdt1_m', 'lvdt2_m', 'v0_m', 'section_theta_rad']:
        meas = s['theta'] if v == 'section_theta_rad' else s[v] if v.startswith('lv') else s['observed_' + v]
        d[v] = 100 * np.sqrt(((meas - s['predicted_' + v]) ** 2).mean()) / abs(meas).max()
    e.append(d)
e = pd.DataFrame(e)

e.columns=['exponent','test_id','batch','model','lvdt1_pct','lvdt2_pct','v0_pct','section_theta_pct']
e.to_csv(dest/'exponent_errors.csv',index=False)
e.drop(columns='test_id').groupby(['exponent','batch','model']).mean().groupby(['exponent','model']).mean().to_csv(dest/'exponent_batch_means.csv')
k = pd.read_csv(root/'results/midas/moment_predictions_oriented.csv', float_precision='round_trip')
g = k[(k.z_up_m < 0) & k.test_id.isin(['M1', 'M3', 'M7', 'M9', 'M10'])]
r = []
data = []
for (test, var, model), s in g.groupby(['test_id', 'variant', 'model']):
    obs = s.observed_M_Nm_oriented
    pred = s.predicted_M_Nm
    peaks = s.assign(a=abs(obs), p=abs(pred)).groupby('target_index')[['a', 'p']].max()
    r.append({'test': test, 'variant': var, 'model': model, 'gauge_nrmse': 100 * np.sqrt(((pred - obs) ** 2).mean()) / abs(obs).max(), 'gauge_peak_nrmse': 100 * np.sqrt(((peaks.a - peaks.p) ** 2).mean()) / peaks.a.max(), 'peak9_error': 100 * (peaks.p[9] / peaks.a[9] - 1)})

    for j,frame in s.groupby('target_index'):
        io=frame.observed_M_Nm_oriented.abs().idxmax()
        ip=frame.predicted_M_Nm.abs().idxmax()
        data.append(dict(test=test,variant=var,model=model,target_index=j,H_N=frame.H_N.iloc[0],
                        observed_peak_Nm=peaks.a[j],predicted_peak_Nm=peaks.p[j],
                        observed_depth_m=-frame.loc[io,'z_up_m'],predicted_depth_m=-frame.loc[ip,'z_up_m'],
                        error_pct=100*(peaks.p[j]/peaks.a[j]-1),same_gauge=io==ip))
pd.DataFrame(r).to_csv(dest/'gauge_summary.csv',index=False)
pd.DataFrame(data).to_csv(dest/'gauge_peaks.csv',index=False)
