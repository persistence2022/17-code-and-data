from pathlib import Path
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
root = here.parent/'Computation'


def breakdown():
    data = root/'results/midas'
    src = pd.read_csv(data/'moment_predictions_oriented.csv',float_precision='round_trip')
    selected = src.loc[(src.variant=='primary') & (src.z_up_m<0)]
    orient = pd.read_csv(data/'moment_orientation.csv',float_precision='round_trip').set_index('test_id')
    ref = pd.read_csv(root/'Coupling/gauge_summary.csv',float_precision='round_trip')
    ref = ref[ref.variant=='primary'].set_index(['test','model'])
    for test in ('M1','M3','M7','M9','M10'):
        frame = selected.loc[selected.test_id==test]
        pred = frame.pivot(index=['target_index','z_up_m'],columns='model',values='predicted_M_Nm')
        obs = frame.pivot(index=['target_index','z_up_m'],columns='model',values='observed_M_Nm_oriented')
        assert obs.M0.equals(obs.M1) and pred.notna().all().all()
        pred['observed'] = obs.M0
        peaks = pred.abs().groupby(level=0).max()
        assert len(peaks)==9
        for name,mat,metric in [('profile',pred,'gauge_nrmse'), ('peak',peaks,'gauge_peak_nrmse')]:
            f,u,o=mat[['M0','M1','observed']].values.T
            def errors(k):
                return 100*np.sqrt(np.mean((np.stack([f,u])-k*o)**2,axis=1))/max(abs(k*o))
            crossing = ((f-u)@(f+u))/(2*o@(f-u))
            assert crossing > 0 and np.isclose(*errors(crossing))
            slope = orient.loc[test,'observed_vs_static_origin_slope']
            scale = 1/abs(slope)
            frozen, updated = errors(1)
            adjusted_f, adjusted_u = errors(scale)
            np.testing.assert_allclose([frozen,updated],[ref.at[(test,i),metric] for i in ('M0','M1')],atol=1e-8,rtol=0)
            yield dict(test=test,quantity=name,count=len(o),frozen_pct=frozen,updated_pct=updated,
                       slope=slope,tie_factor=crossing,common_factor=scale,
                       scaled_frozen_pct=adjusted_f,scaled_updated_pct=adjusted_u)


if __name__=='__main__':
    pd.DataFrame(breakdown()).to_csv(here/'gauge_sensitivity.csv',index=False)

