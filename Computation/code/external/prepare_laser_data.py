from pathlib import Path
import csv

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/external/laser'
OUT.mkdir(exist_ok=True,parents=True)
targets=[]
for test in ['T7','T5','T1','T4','T2','T3','T6']:
    with (ROOT/'reference/Li2022_SI'/f'{test}_observations.csv').open(encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f))
    cap=max(float(r['force_N']) for r in rows)
    for index in range(1,10):
        fraction=index/10
        force=cap*fraction
        for low,high in zip(rows,rows[1:]):
            a,b=float(low['force_N']),float(high['force_N'])
            if a<=force<=b and b>a:
                weight=(force-a)/(b-a)
                role='development_fit' if test=='T7' else 'development_diagnostic' if test=='T5' else 'source_quality_diagnostic' if test=='T1' else 'heldout_exploratory'
                targets.append(dict(test_id=test,target_fraction=fraction,H_N=force,
                    piston_m=(1-weight)*float(low['piston_m'])+weight*float(high['piston_m']),
                    source_row_low=low['source_row'],source_row_high=high['source_row'],interpolation_weight=weight,
                    laser1_m=(1-weight)*float(low['laser_1_m'])+weight*float(high['laser_1_m']),role=role))
                break
        else:raise ValueError(f'{test} has no first upward crossing of {force}')
for name,data in [('evaluation_targets.csv',targets),('development_targets.csv',[r for r in targets if r['test_id']=='T7'])]:
    with (OUT/name).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
