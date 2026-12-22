from pathlib import Path
import csv,io
import numpy as np
import pandas as pd
STAGE=Path(__file__).resolve().parents[2]
SRC=STAGE/'reference/midas_source'
OUT=STAGE/'reference/midas_transfer';OUT.mkdir(exist_ok=True)
roles={4:'calibration',8:'development',1:'geometry_evaluation',2:'geometry_evaluation',3:'geometry_evaluation',7:'geometry_evaluation',9:'geometry_evaluation',10:'geometry_evaluation',11:'density_challenge',5:'saturation_challenge',6:'saturation_challenge',12:'saturation_challenge'}
metadata=[];targets=[];moments=[];qc=[];raws=[]
for path in sorted(SRC.glob('*.csv')):
 lines=path.read_text(encoding='utf-8-sig').splitlines();b=next(i for i,s in enumerate(lines) if s.startswith('# Monotonic Loading Results'));c=next(i for i,s in enumerate(lines) if s.startswith('# Bending Moment by Depth'))
 a=next(i for i,s in enumerate(lines) if s.startswith('# Test Metadata'))
 m=dict(csv.reader(s for s in lines[a+2:b] if s));d=pd.read_csv(io.StringIO('\n'.join(lines[b+1:c])));bm=pd.read_csv(io.StringIO('\n'.join(lines[c+1:])))
 n=int(path.stem.split('_')[0][1:]);sid=f'M{n}';g=float(m['Centrifuge g-level [g]']);e=float(m['Void Ratio [-]']);gs=float(m['Specific Gravity (Gs)']);rho=float(m['Sand Density [g/cm3]'])*1000
 medium='viscous_fluid' if '_VF' in path.stem else ('water' if '_W' in path.stem else 'dry')
 gamma=(rho if medium=='dry' else (gs-1)/(1+e)*1000)*9.81
 meta=dict(test_id=sid,source_name=path.name,date=m['Test Date'],batch=m['Test Date'],pile_id=m['Pile Used'],role=roles[n],medium=medium,g_level=g,D_m=float(m['Pile Diameter [m]'])*g,L_m=float(m['Pile Length [m]'])*g,t_m=float(m['Wall Thickness [m]'])*g,h_m=float(m['Loading Eccentricity [m]'])*g,a1_m=float(m['Height of LVDT1 [m]'])*g,a2_m=float(m['Height of LVDT2 [m]'])*g,E_Pa=float(m["Young's Modulus [kPa]"])*1000,Dr=float(m['Sand Relative Density [-]']),void_ratio=e,Gs=gs,source_reported_density_kg_m3=rho,rho_d_kg_m3=gs/(1+e)*1000,gamma_eff_N_m3=gamma)
 metadata.append(meta)
 force=d['LoadCell [kN]'].to_numpy()*1000*g*g;maxidx=int(np.argmax(force));run=np.maximum.accumulate(force);drops=np.where((run-force>0.05*np.max(force)) & (np.arange(len(force))<=maxidx))[0]
 stop=int(np.argmax(force[:drops[0]+1])) if len(drops) else maxidx
 maximum=force[stop];assert maximum>0 and stop>=2
 raw=d.copy();raw.insert(0,'test_id',sid);raw['source_row']=np.arange(len(raw));raw['initial_loading_segment']=np.arange(len(raw))<=stop;raws.append(raw)
 for j,frac in enumerate(np.arange(.1,1,.1)):
  f=maximum*frac;hi=int(np.where(force[:stop+1]>=f)[0][0]);lo=max(0,hi-1);assert hi>lo and force[hi]>force[lo];w=(f-force[lo])/(force[hi]-force[lo])
  val=lambda col:float((1-w)*d[col].iloc[lo]+w*d[col].iloc[hi])
  row=dict(test_id=sid,role=roles[n],batch=m['Test Date'],target_index=j+1,force_fraction=float(frac),H_N=f,source_row_low=lo,source_row_high=hi,interpolation_weight=w,lvdt1_m=val('LVDT1 [m]')*g,lvdt2_m=val('LVDT2 [m]')*g,observed_v0_m=val('Mudline Displacement [m]')*g,observed_theta_deg=val('Mudline Rotation [deg]'),calibration_used=n==4 and j<5)
  row['observed_v_over_D']=abs(row['observed_v0_m'])/meta['D_m'];targets.append(row)
  cl=f"Step {int(d.Step.iloc[lo])} [kNm]";ch=f"Step {int(d.Step.iloc[hi])} [kNm]"
  assert cl in bm and ch in bm
  mv=((1-w)*bm[cl]+w*bm[ch]).to_numpy()*1000*g**3
  for depth,moment in zip(bm['Depth [m]'].to_numpy()*g,mv):moments.append(dict(test_id=sid,target_index=j+1,H_N=f,z_up_m=depth,observed_M_Nm=moment))
 qc.append(dict(test_id=sid,total_rows=len(d),initial_segment_last_row=stop,first_global_peak_row=maxidx,initial_peak_H_N=maximum,full_peak_H_N=float(np.max(force)),unloading_cut_applied=bool(len(drops)),later_rows_preserved=len(d)-stop-1,negative_force_increments_total=int(np.sum(np.diff(force)<0))))
assert len(metadata)==12 and len(targets)==108
for name,rows in [('metadata',metadata),('targets',targets),('moment_targets',moments),('loading_intervals',qc)]:pd.DataFrame(rows).to_csv(OUT/f'{name}.csv',index=False,float_format='%.17g')
pd.concat(raws).to_csv(OUT/'complete_source_timeseries.csv',index=False,float_format='%.17g')
