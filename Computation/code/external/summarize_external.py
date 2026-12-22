import csv, math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results'/'external'/'laser'
def read(p):return list(csv.DictReader(p.open(encoding='utf-8-sig')))
def write(p,r):
 with p.open('w',newline='',encoding='utf-8') as f:
  w=csv.DictWriter(f,fieldnames=r[0].keys());w.writeheader();w.writerows(r)

rows=read(OUT/'external_predictions.csv')
                                                                                      
for r in rows:r['response_in_pisa_domain']=str(r['response_in_pisa_domain'].lower() in ('1','true')).lower()
summary=[]
for test in dict.fromkeys(r['test_id'] for r in rows):
 allr=[r for r in rows if r['test_id']==test]
 for domain in ['all','within_response_domain']:
  r=[x for x in allr if x['status']=='ok' and (domain=='all' or x['response_in_pisa_domain']=='true')]
  e=[float(x['signed_error_m']) for x in r];obs=[float(x['observed_laser1_m']) for x in r]
  rmse=math.sqrt(sum(t*t for t in e)/len(e)) if e else math.nan
  summary.append(dict(test_id=test,role=allr[0]['role'],domain=domain,planned_points=len(allr),valid_in_subset=len(r),RMSE_m=rmse,scaled_RMSE=rmse/max(map(abs,obs)) if obs else math.nan))
write(OUT/'response_domain_summary.csv',summary)

                                                                         
Dr=.81;A=.5150+2.883*Dr;B=.1695-.7018*Dr;C=6.505-2.985*Dr;D=-.007969-.4299*Dr;E=.09952+.7996*Dr;F=.03988-.1606*Dr
qa=B*D;qb=A*D+B*C-F;qc=A*C-E
roots=sorted([(-qb-math.sqrt(qb*qb-4*qa*qc))/(2*qa),(-qb+math.sqrt(qb*qb-4*qa*qc))/(2*qa)])
coefficients=[]
for r in read(ROOT/'reference'/'Li_test_metadata.csv'):
 ld=float(r['L_D']);xu=A+B*ld;k=C+D*ld;yu=E+F*ld
 coefficients.append(dict(test_id=r['test_id'],L_D=ld,toe_H_xu=xu,toe_H_k=k,toe_H_yu=yu,toe_H_xu_k_minus_yu=xu*k-yu,toe_M_yu=.09981+.3710*Dr+(.01998-.09041*Dr)*ld,p_k_at_toe=8.731-.6982*Dr-.9178*ld,published_geometry_domain=2<=ld<=6))
write(OUT/'constitutive_admissibility.csv',coefficients)
