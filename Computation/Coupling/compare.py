from itertools import permutations
from pathlib import Path

import numpy as np
import pandas as pd

dest=Path(__file__).resolve().parent
root=dest.parent
matlab=dest/'shared_states.csv'
output=dest/'cases.csv'
def read(p):
    return pd.read_csv(p,float_precision='round_trip')
v=read(root/'results/mechanism/formal/vertex_responses.csv')
paths=read(root/'results/core/formal/path_states.csv')
p=paths.query("quantity=='displacement'").groupby('path_id').apply(
    lambda g: (abs(g.response)/g.D_actual_m).max(),include_groups=False)
a=read(matlab)
assert len(v)==3456 and len(p)==108 and len(a)==288
def rank(X,bits):
    eff=[]
    for perm in permutations(range(len(bits))):
        increments=np.zeros(len(bits))
        s=0
        for j in perm:
            increments[j]=X[s+bits[j]]-X[s]
            s+=bits[j]
        eff.append(increments)
    phi=np.mean(eff,axis=0)
    assert np.isclose(phi.sum(),X[15]-X[0],rtol=1e-10,atol=1e-14)
    return 100*abs(phi)/sum(abs(phi)),np.argmax(np.abs(eff),axis=1)
names=['p','m','Hb','Mb']
cols=['displacement','rotation','fixed_moment','max_moment']
short=['v','t','F','M']
stats=[]
for key,frame in v.groupby('path_id'):
    r=frame.iloc[0]
    Y=frame.pivot(index='mask',columns='quantity',values='response').loc[range(16),cols].values
    shared=Y.copy()
    sand=r.soil_id>1
    if sand:
        d=a[a.path_id==key]
        assert sorted(d['mask'])==[1,2,5,6,9,10,13,14]
        shared[d['mask'].to_numpy()]=d[cols].values
        assert np.allclose(Y[[0,15]],shared[[0,15]],rtol=1e-7,atol=0)
    row=dict(path=key,soil=r.soil_id,geometry=r.geometry_id,load=r.load_fraction,delta=r.diameter_step,
             peak_M1_MNm=Y[15,3]/1e6,peak_gap_MNm=abs(Y[15,3]-Y[0,3])/1e6,
             excess_gap_pct=100*abs(Y[15,3]-Y[0,3])/(Y[15,3]-r.H_N*r.h_m))
    for j,label in enumerate(short):
        X=Y[:,j]
                                                                              
        phi=np.zeros(4)
        for order in permutations(range(4)):
            k=0
            for i in order:
                phi[i]+=(X[k+(1<<i)]-X[k])/24
                k+=1<<i
        top=np.argmax(abs(phi))
        radius=min(min(abs(phi[top]-v),.75*abs(phi[top]+v)) for j0,v in enumerate(phi) if j0!=top)
        row[label+'_tau_A']=radius
        row[label+'_omega_B_over_tau_A']=np.ptp(shared[:,j]-X)/radius
        row[label+'_frozen_error_pct']=100*abs(X[0]/X[15]-1)
                                                                                          
        single_error=abs(X[[1,2,4,8]]-X[15])
        row[label+'_best_single']=names[single_error.argmin()]
        row[label+'_group_update_residual_pct']=100*abs(X[3]/X[15]-1)
        joint,_=rank(X,[3,4,8])
        row[label+'_group_share']=joint[0]
        row[label+'_group_winner']=['pm','Hb','Mb'][joint.argmax()]
        for z,Z in enumerate((Y,shared)):
            tag='AB'[z]+'_'+label
            S,O=rank(Z[:,j],[1,2,4,8])
            row[tag+'_leader']=names[S.argmax()]
            row[tag+'_p_pct'],row[tag+'_m_pct']=S[:2]
            row[tag+'_order_count']=int((O==S.argmax()).sum())
            if z==0:
                row[label+'_first_residual_pct']=100*single_error[S.argmax()]/abs(X[15])
                row[label+'_first_worse']=bool(single_error[S.argmax()]>abs(X[0]-X[15]))
    for name,Z in zip('AB',[Y,shared]):
        row[name+'_range']=max(p[key],max(abs(Z[:,0]))/r.D_actual_m)<=.10
        pair=(row[name+'_v_leader']=='p' and row[name+'_M_leader']=='m')
        row[name+'_pair']=pair
        row[name+'_all_orders']=pair and min(row[name+'_v_order_count'],row[name+'_M_order_count'])==24
    row['flipped']=row['A_M_leader']!=row['B_M_leader']
    stats.append(row)
df=pd.DataFrame(stats)
assert (df.A_range==df.B_range).all()
for label in short:
    sand=df[df.soil>1]
    flip=sand['A_'+label+'_leader']!=sand['B_'+label+'_leader']
    stable=sand[label+'_omega_B_over_tau_A']<1
    assert not (flip & stable).any()
df.to_csv(output,index=False)
