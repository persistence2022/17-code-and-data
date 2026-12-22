function cfg=external_model(Gref,ne,nu,kappa)
if nargin<2,ne=40;end
if nargin<3,nu=.30;end
if nargin<4,kappa=.50;end
cfg=pisa_config('dunkirk');cfg.section='exact_annulus';cfg.E_Pa=74e9;
cfg.nu=nu;cfg.shear_factor=kappa;cfg.n_elements=ne;
cfg.soil_function=@(z)struct('G0_Pa',Gref*sqrt(z(:)/5),...
 'sigma_v_eff_Pa',(2043-1000)*9.81*z(:),'Dr_fraction',.81+zeros(size(z(:))));
cfg.source_label='NE34 effective single-scale response calibration';
cfg.allow_extrapolation=true;
end
