from pathlib import Path
import numpy as np
import pandas as pd
from itertools import permutations

dest=Path(__file__).resolve().parent
paths=pd.read_csv(dest/'sand_extension.csv',float_precision='round_trip')
out=[]
for _,row in paths.iterrows():
    for label,bits,names in [('A',[1,18,4,8],['p','m','Hb','Mb']),
                             ('B',[17,2,4,8],['p','m','Hb','Mb']),
                             ('joint',[19,4,8],['pm','Hb','Mb'])]:
        for q in ('u','M'):
            x=np.array([row[f'{q}_mask{i:02}'] for i in range(32)])
            increments=[]
            for order in permutations(range(len(bits))):
                start=0
                effect=np.empty(len(bits))
                for i in order:
                    effect[i]=x[start+bits[i]]-x[start]
                    start+=bits[i]
                increments.append(effect)
            phi=np.mean(increments,axis=0)
            share=100*abs(phi)/abs(phi).sum()
            dominant=np.argmax(np.abs(increments),axis=1)
            for i,name in enumerate(names):
                out.append(dict(path_id=row.path_id,grouping=label,output=q,channel=name,
                                allocation=phi[i],share_pct=share[i],orders_led=(dominant==i).sum(),
                                order_count=len(increments)))
pd.DataFrame(out).to_csv(dest/'grouped_states.csv',index=False)
