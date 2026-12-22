function run_channel_factorial(mode)
if nargin<1,mode='formal';end
thisDir=fileparts(mfilename('fullpath'));codeRoot=fileparts(thisDir);stageRoot=fileparts(codeRoot);
addpath(codeRoot,thisDir,fullfile(codeRoot,'model','code'),fullfile(codeRoot,'model','pisa_model'));
out=fullfile(stageRoot,'results','mechanism',mode);
if ~isfolder(out),mkdir(out);end
C=core_config('formal');rng(C.seed,'twister');
factorPath=fullfile(stageRoot,'results','core','formal','factorial_results.csv');
designPath=fullfile(stageRoot,'results','core','formal','design_matrix.csv');
old=readtable(factorPath,'TextType','string');design=readtable(designPath,'TextType','string');
contexts=old(old.quantity=="displacement",:);
vertices=struct([]);effects=struct([]);allocation=struct([]);summaries=struct([]);
quantities=["displacement","rotation","fixed_moment","max_moment"];units=["m","rad","N m","N m"];channels=["p","m","Hb","Mb"];
for i=1:height(contexts)
 r=contexts(i,:);id=char(r.path_id);d=design(design.soil_id==r.soil_id&design.geometry_id==r.geometry_id,:);
 [base,~]=design_config(r.soil_case);base.n_elements=C.n_elements;
 g=[d.D0_m,d.wall_m,d.L_m,d.h_m];D=r.D_actual_m;D0=r.D0_m;
 loading=struct('H_N',linspace(0,r.H_N,C.load_steps)','M_Nm',-r.h_m*linspace(0,r.H_N,C.load_steps)');
 Q=nan(16,4);
 for mask=0:15
    cfg=base;cfg.soil_diameter_m=D;cfg.channel_diameters_m=D0+double(bitget(mask,1:4))*(D-D0);
    cfg.allow_extrapolation=false;sol=solve_pisa(cfg,D,g(2),g(3),loading);a=pisa_assemble(cfg,D,g(2),g(3));
    [response,~,peak]=core_outputs(a,sol.all_dofs(:,end),C);
    state=struct('path_id',id,'mask',mask,'channel_diameters_m',cfg.channel_diameters_m,...
      'response',response,'peak_depth_m',peak,'q',sol.all_dofs(:,end),'runtime_s',sol.runtime_seconds,...
      'relative_residual',max(sol.response.relative_residual),'parameter_domain',sol.domain.all_in_domain);
   Q(mask+1,:)=state.response';
   for j=1:4
    row=common(r,quantities(j),units(j));row.mask=mask;row.update_p=bitget(mask,1);row.update_m=bitget(mask,2);row.update_Hb=bitget(mask,3);row.update_Mb=bitget(mask,4);
    row.response=Q(mask+1,j);row.relative_residual=state.relative_residual;row.parameter_domain=state.parameter_domain;
    row.response_range=abs(state.response(1))/D<=.1;vertices=[vertices;row];
   end
 end
 [contrast,phi,order]=channel_contrasts(Q);
 dimensionScale=[D,1,abs(r.H_N*r.h_m),abs(r.H_N*r.h_m)];
 for j=1:4
  scale=max(abs(Q(end,j)),dimensionScale(j));
  delta=Q(end,j)-Q(1,j);gapScale=max(abs(delta),1e-8*scale);
  for mask=1:15
   row=common(r,quantities(j),units(j));row.mask=mask;row.interaction_order=order(mask+1);row.contrast=contrast(mask+1,j);
   row.signed_gap_scaled=contrast(mask+1,j)/gapScale;effects=[effects;row];
  end
  for factor=1:4
   row=common(r,quantities(j),units(j));row.channel=channels(factor);row.allocation=phi(factor,j);row.signed_gap_scaled=phi(factor,j)/gapScale;allocation=[allocation;row];
  end
  row=common(r,quantities(j),units(j));row.total_update=delta;row.gap_scale=gapScale;row.small_gap=abs(delta)<1e-8*scale;
  row.first_order=sum(contrast(order==1,j));row.second_order=sum(contrast(order==2,j));row.third_order=sum(contrast(order==3,j));row.fourth_order=sum(contrast(order==4,j));
  row.absolute_higher_order=sum(abs(contrast(order>=2,j)));row.absolute_all_contrasts=sum(abs(contrast(2:end,j)));
  row.cancellation_index=1-abs(delta)/max(row.absolute_all_contrasts,realmin);
  row.contrast_closure=abs(sum(contrast(2:end,j))-delta)/max(abs(delta),scale*1e-12);
  row.allocation_closure=abs(sum(phi(:,j))-delta)/max(abs(delta),scale*1e-12);
  summaries=[summaries;row];
 end
end
core_write(vertices,fullfile(out,'vertex_responses.csv'));core_write(effects,fullfile(out,'interaction_contrasts.csv'));
core_write(allocation,fullfile(out,'channel_allocation.csv'));core_write(summaries,fullfile(out,'context_summary.csv'));
end
function row=common(r,quantity,unit)
row=struct('path_id',r.path_id,'soil_id',r.soil_id,'soil_case',r.soil_case,'geometry_id',r.geometry_id,...
 'load_fraction',r.load_fraction,'diameter_step',r.diameter_step,'quantity',quantity,'unit',unit,...
 'D0_m',r.D0_m,'D_actual_m',r.D_actual_m,'L_m',r.L_m,'h_m',r.h_m,'H_N',r.H_N);
end
