from pathlib import Path
import pandas as pd
import numpy as np

root=Path(__file__).resolve().parents[1]/'results'
r=pd.read_csv(root/'formal/reference.csv',float_precision='round_trip')
fine=pd.read_csv(root/'mesh80_tol1e8/reference.csv',float_precision='round_trip')
assert r.id.equals(fine.id)
limits=[.2,np.deg2rad(.5)]
common=np.isfinite(r.v_ref_m)&np.isfinite(fine.v_ref_m)
mesh=pd.DataFrame(dict(id=r.id,geometry_id=r.geometry_id,jointly_available=common.astype(int),
    relative_displacement_change=abs(r.v_ref_m-fine.v_ref_m)/abs(fine.v_ref_m),
    relative_rotation_change=abs(r.theta_ref_rad-fine.theta_ref_rad)/abs(fine.theta_ref_rad),
    utilisation40=(abs(r[['v_ref_m','theta_ref_rad']].to_numpy())/limits).max(axis=1),
    utilisation80=(abs(fine[['v_ref_m','theta_ref_rad']].to_numpy())/limits).max(axis=1)))
mesh.to_csv(root/'formal/mesh_comparison.csv',index=False,float_format='%.17g')
