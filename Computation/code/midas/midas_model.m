function cfg=midas_model(meta,Gref,exponent,lawD,ne)
if nargin<5,ne=40;end
cfg=pisa_config('dunkirk');cfg.section='exact_annulus';cfg.E_Pa=meta.E_Pa;
cfg.nu=.30;cfg.shear_factor=.50;cfg.n_elements=ne;cfg.allow_extrapolation=true;
cfg.soil_diameter_m=lawD;
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
allmeta=readtable(fullfile(root,'reference','midas_transfer','metadata.csv'),'TextType','string');
cal=allmeta(allmeta.test_id=="M4",:);assert(height(cal)==1);ecal=cal.void_ratio;
f=@(e)(2.97-e).^2./(1+e);ratio=f(meta.void_ratio)/f(ecal);
cfg.soil_function=@(z)struct('G0_Pa',Gref*ratio*(meta.gamma_eff_N_m3*z(:)/1e5).^exponent,...
    'sigma_v_eff_Pa',meta.gamma_eff_N_m3*z(:),'Dr_fraction',meta.Dr+zeros(size(z(:))));
cfg.source_label='MIDAS effective single-scale calibration with explicit stress and void-ratio scaling';
end
