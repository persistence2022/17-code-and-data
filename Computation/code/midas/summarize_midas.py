from pathlib import Path
import pandas as pd
import numpy as np
R=Path(__file__).resolve().parents[2];O=R/'results/midas'
P=pd.read_csv(O/'predictions.csv',float_precision='round_trip');B=pd.read_csv(O/'moment_predictions.csv',float_precision='round_trip')
M=pd.read_csv(R/'reference/midas_transfer/metadata.csv',float_precision='round_trip')
metrics=[]
outputs={'lvdt1':('lvdt1_m','predicted_lvdt1_m','m'),'lvdt2':('lvdt2_m','predicted_lvdt2_m','m'),'mudline_displacement':('observed_v0_m','predicted_v0_m','m'),'derived_rotation':('observed_theta_deg','predicted_observation_rotation_deg','deg')}
for keys,d in P.groupby(['variant','model','test_id'],sort=False):
 for scope in ['all_targets','observed_response_range','calibration_targets','same_geometry_high_load']:
  s=d
  if scope=='observed_response_range':s=d[d.observed_response_range==1]
  if scope=='calibration_targets':s=d[(d.test_id=='M4') & (d.target_index<=5)]
  if scope=='same_geometry_high_load':s=d[(d.test_id=='M4') & (d.target_index>5)]
  if len(s)==0:continue
  good=s.status=='ok'
  for name,(obs,pred,unit) in outputs.items():
   e=s.loc[good,pred]-s.loc[good,obs];scale=s[obs].abs().max();full_scale=d[obs].abs().max()
   metrics.append(dict(variant=keys[0],model=keys[1],test_id=keys[2],role=d.role.iloc[0],batch=d.batch.iloc[0],scope=scope,output=name,unit=unit,planned=len(s),successful=int(good.sum()),RMSE=float(np.sqrt(np.mean(e**2))) if len(e) else np.nan,normalised_RMSE_pct=float(100*np.sqrt(np.mean(e**2))/scale) if len(e) else np.nan,scope_observation_scale=scale,full_test_observation_scale=full_scale,full_test_normalised_RMSE_pct=float(100*np.sqrt(np.mean(e**2))/full_scale) if len(e) else np.nan,normalisation_rule='current_scope_max_absolute_observation',bias=float(e.mean()) if len(e) else np.nan,max_absolute_error=float(e.abs().max()) if len(e) else np.nan,observed_response_outside=int((s.observed_response_range==0).sum()),predicted_response_outside=int(((s.predicted_response_range==0)&good).sum()),published_calibration_domain=bool(s.published_domain.all())))
S=pd.DataFrame(metrics);S.to_csv(O/'prediction_metrics.csv',index=False,float_format='%.17g')
q=S[(S.variant=='primary')&(S.scope=='all_targets')]
wide=q.pivot(index=['test_id','role','batch','output'],columns='model',values='normalised_RMSE_pct').reset_index()
wide['M1_minus_M0_percentage_points']=wide.M1-wide.M0
wide.to_csv(O/'paired_error_comparison.csv',index=False,float_format='%.17g')
bs=[]
for keys,d in B.groupby(['variant','model','test_id'],sort=False):
 for region in ['all_depths','embedded','above_ground']:
  s=d if region=='all_depths' else d[d.z_up_m<0] if region=='embedded' else d[d.z_up_m>=0]
  e=s.predicted_M_Nm-s.observed_M_Nm;ok=np.isfinite(e)
  bs.append(dict(variant=keys[0],model=keys[1],test_id=keys[2],region=region,planned=len(s),successful=int(ok.sum()),normalised_RMSE_pct=float(100*np.sqrt(np.mean(e[ok]**2))/s.observed_M_Nm.abs().max()) if ok.any() else np.nan,max_absolute_error_Nm=float(e[ok].abs().max()) if ok.any() else np.nan))
pd.DataFrame(bs).to_csv(O/'moment_metrics.csv',index=False,float_format='%.17g')
batch=[]
for keys,d in wide[wide.role=='geometry_evaluation'].groupby(['batch','output']):
 complete=d[['M0','M1']].notna().all(axis=1)
 batch.append(dict(batch=keys[0],output=keys[1],planned_tests=len(d),paired_computable=int(complete.sum()),M0_mean_pct=float(d.loc[complete,'M0'].mean()),M1_mean_pct=float(d.loc[complete,'M1'].mean()),paired_change_pp=float(d.loc[complete,'M1_minus_M0_percentage_points'].mean()),all_planned_pairs_computable=bool(complete.all())))
pd.DataFrame(batch).to_csv(O/'batch_metrics.csv',index=False,float_format='%.17g')
cluster=[]
for name,d in pd.DataFrame(batch).groupby('output'):
 cluster.append(dict(output=name,date_clusters=len(d),planned_tests=int(d.planned_tests.sum()),paired_computable_tests=int(d.paired_computable.sum()),conditional_equal_date_M0_NRMSE_pct=float(d.M0_mean_pct.mean()),conditional_equal_date_M1_NRMSE_pct=float(d.M1_mean_pct.mean()),conditional_equal_date_change_pp=float(d.paired_change_pp.mean()),all_planned_pairs_computable=bool(d.all_planned_pairs_computable.all()),aggregation_scope='Equal date weights conditional on computable pairs. Failed planned tests remain in coverage denominator.'))
pd.DataFrame(cluster).to_csv(O/'conditional_date_aggregate.csv',index=False,float_format='%.17g')
sens=pd.read_csv(R/'sensitivity/midas/sensitivity.csv',float_precision='round_trip');checks=[]
for name,d in sens.groupby('check'):
 for out in ['lvdt1','lvdt2','v0','rotation_deg']:
  checks.append(dict(check=name,output=out,max_relative_difference_pct=float(100*((d['check_'+out]-d['baseline_'+out]).abs()/d['baseline_'+out].abs().clip(lower=1e-12)).max())))
pd.DataFrame(checks).to_csv(O/'sensitivity_summary.csv',index=False,float_format='%.17g')
primary=q[(q.model=='M1')&(q.output.isin(['lvdt1','lvdt2']))]
test=primary.groupby(['test_id','role']).agg(max_two_channel_NRMSE_pct=('normalised_RMSE_pct','max'),successful_targets=('successful','min'),planned_targets=('planned','min'),observed_response_outside=('observed_response_outside','max'),predicted_response_outside=('predicted_response_outside','max'),published_calibration_domain=('published_calibration_domain','all')).reset_index()
test['two_channel_error_benchmark_met']=(test.max_two_channel_NRMSE_pct<=10)&(test.successful_targets==test.planned_targets)
test.to_csv(O/'test_adequacy.csv',index=False,float_format='%.17g')
