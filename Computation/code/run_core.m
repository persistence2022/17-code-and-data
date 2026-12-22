function run_core(mode)
if nargin<1,mode='formal';end
codeRoot=fileparts(mfilename('fullpath'));stageRoot=fileparts(codeRoot);
addpath(fullfile(codeRoot,'model','pisa_model'),fullfile(codeRoot,'model','code'));
assert(any(strcmp(mode,{'example','formal'})),'Unknown execution mode');C=core_config(mode);rng(C.seed,'twister');
resultMode=mode;resdir=fullfile(stageRoot,'results','core',resultMode);valdir=fullfile(stageRoot,'sensitivity','core',resultMode);
if ~isfolder(resdir),mkdir(resdir);end;if ~isfolder(valdir),mkdir(valdir);end
states=fullfile(resdir,'solutions');
if ~isfolder(states),mkdir(states);end
core_write(core_gradients(C),fullfile(valdir,'gradient_errors.csv'));
summ=struct([]);paths=struct([]);factor=struct([]);diagnostic=struct([]);numerics=struct([]);cost=struct([]);design=struct([]);scaling=struct([]);
names=["displacement","rotation","fixed_moment","max_moment"];units=["m","rad","N m","N m"];
for soilid=1:numel(C.soils)
 [base,gg]=design_config(C.soils{soilid});base.n_elements=C.n_elements;ratio=gg(2)/gg(1);
 for geo=1:size(C.geometry,1)
  b=C.geometry(geo,:);g=[b(1),ratio*b(1),b(1)*b(2),b(1)*b(3)];D0=g(1);
   loading=struct('control','head_displacement','w_m',linspace(0,C.href_displacement_ratio*D0,C.load_steps)','eccentricity_m',g(4));
   reference=solve_pisa(base,g(1),g(2),g(3),loading);
  Href=reference.response.H_N(end);assert(isfinite(Href)&&Href>0);
  design=[design;struct('soil_id',soilid,'soil_case',string(C.soils{soilid}),'geometry_id',geo,'role',string(C.geometry_role{geo}),...
   'D0_m',g(1),'wall_m',g(2),'L_m',g(3),'h_m',g(4),'Href_N',Href,'Href_w_over_D',C.href_displacement_ratio)];
  for il=1:numel(C.load_fractions)
   H=Href*C.load_fractions(il);
   for is=1:numel(C.steps)
    step=C.steps(is);id=sprintf('S%d_G%d_H%d_D%d',soilid,geo,il,is);
    cfg=C;cfg.do_fd=geo==1&&il==numel(C.load_fractions)&&step==.1;
    cfg.do_mesh=geo==2&&il==numel(C.load_fractions)&&abs(step)==.1;
    S=core_path(base,g,H,step,cfg);
    save(fullfile(states,[id '.mat']),'S','g','H','step','cfg','-v7');
    for j=1:4
     common=struct('path_id',string(id),'soil_id',soilid,'soil_case',string(C.soils{soilid}),'geometry_id',geo,'role',string(C.geometry_role{geo}),...
      'load_fraction',C.load_fractions(il),'diameter_step',step,'quantity',names(j),'unit',units(j),'D0_m',D0,'D_actual_m',D0*(1+step),'L_m',g(3),'h_m',g(4),'H_N',H);
     exact=S.Q(end,j);scale=max(abs(exact),S.scale(j)*1e-8);pred=[S.T1(j),S.correct.Q(j,1),S.correct.Q(j,2)];methods=["T1","FRC1","FRC2"];
     for m=1:3
      row=common;row.method=methods(m);row.method_status="finite";if m>1,row.method_status=S.correct.method_status(m-1);end
      if ~isfinite(pred(m)),row.method_status="nonfinite_prediction";end
      row.frozen_response=S.Q(1,j);row.reference_response=exact;row.prediction=pred(m);row.absolute_error=abs(pred(m)-exact);row.output_scaled_error=abs(pred(m)-exact)/scale;
      row.update_difference=S.exact(j);row.gap_scaled_error=abs(pred(m)-exact)/max(abs(S.exact(j)),S.scale(j)*1e-8);row.small_gap=abs(S.exact(j))<S.scale(j)*1e-8;
      row.pass_1pct=row.output_scaled_error<=.01;row.pass_5pct=row.output_scaled_error<=.05;row.parameter_domain=S.domain;row.response_domain=S.response_domain;row.peak_switch=S.peak_switch;
      summ=[summ;row];
     end
     for k=1:5
      row=common;row.path_s=C.path_nodes(k);row.response=S.Q(k,j);row.derivative=S.G(k,j);row.peak_depth_m=S.peak_depth(k);row.relative_residual=max(S.states{k}.response.relative_residual);paths=[paths;row];
     end
     row=common;row.derivative_change=S.G(end,j)-S.G(1,j);row.source_part=S.source_part(j);row.transfer_part=S.transfer_part(j);row.closure_error=abs(row.derivative_change-row.source_part-row.transfer_part);
     row.cross00=S.cross(1,j);row.cross01=S.cross(2,j);row.cross10=S.cross(3,j);row.cross11=S.cross(4,j);row.path_integral=S.simpson5(j);row.exact_gap=S.exact(j);row.integral_error=abs(S.simpson5(j)-S.exact(j))/max(abs(S.exact(j)),S.scale(j)*1e-8);row.quadrature_change=abs(S.simpson5(j)-S.simpson3(j))/max(abs(S.exact(j)),S.scale(j)*1e-8);diagnostic=[diagnostic;row];
     if ~isempty(S.factorial)
      row=common;f=S.factorial;row.Q00=f.Q00(j);row.Q10=f.Q10(j);row.Q01=f.Q01(j);row.Q11=f.Q11(j);row.p_main=f.p_main(j);row.other_main=f.other_main(j);row.interaction=f.interaction(j);row.closure_error=abs(S.exact(j)-sum([row.p_main,row.other_main,row.interaction]));factor=[factor;row];
     end
     if step==.1
      for kk=[4 3 1]
       row=common;row.start_s=C.path_nodes(kk);row.soil_step=.1*(1-C.path_nodes(kk));row.Ds_start_m=D0*(1+.1*C.path_nodes(kk));
       row.exact_gap=S.Q(end,j)-S.Q(kk,j);row.t1_gap=row.soil_step*D0*S.G(kk,j);row.absolute_remainder=abs(row.t1_gap-row.exact_gap);row.output_scaled_remainder=row.absolute_remainder/scale;row.fixed_beam_D_m=D0*1.1;
       scaling=[scaling;row];
      end
     end
     if ~isempty(S.fd)
      row=common;row.check="adjoint_solved_fd";row.value=abs(S.G(3,j)-S.fd(j))/max(abs(S.fd(j)),S.scale(j)*1e-8/D0);row.tolerance=1e-4;numerics=[numerics;row];
     end
     if ~isempty(S.mesh)
      for k=1:2
       row=common;row.check="mesh_endpoint_"+k;row.value=abs(S.Q(1+4*(k-1),j)-S.mesh.Q80(k,j))/max(abs(S.mesh.Q80(k,j)),S.scale(j)*1e-8);row.tolerance=NaN;numerics=[numerics;row];
      end
     end
    end
    cost=[cost;struct('path_id',string(id),'soil_id',soilid,'geometry_id',geo,'role',string(C.geometry_role{geo}),'load_fraction',C.load_fractions(il),'diameter_step',step,...
     'frozen_s',S.states{1}.runtime_seconds,'target_from_zero_s',S.endpoint_runtime_s,'t1_extra_s',S.derivative_time_s(1),'frc1_extra_s',S.correct.time_s(1),'frc2_extra_s',S.correct.time_s(2),...
     'warm_full_extra_s',S.correct.warm_time_s,'warm_linear_solves',S.correct.warm_linear_solves,'warm_residual_evaluations',S.correct.warm_residual_evaluations,...
     'warm_converged',S.correct.warm_converged,'warm_relative_residual',S.correct.warm_relative_residual,'warm_max_output_error',max(abs((S.correct.warm_Q'-S.Q(end,:))./max(abs(S.Q(end,:)),S.scale*1e-8))),...
     'frc1_residual',S.correct.residual(1),'frc2_residual',S.correct.residual(2))];
   end
  end
 end
end
    core_write(summ,fullfile(resdir,'prediction_results.csv'));core_write(paths,fullfile(resdir,'path_states.csv'));core_write(factor,fullfile(resdir,'factorial_results.csv'));
    core_write(diagnostic,fullfile(resdir,'mechanism_diagnostics.csv'));core_write(numerics,fullfile(valdir,'solution_errors.csv'));core_write(cost,fullfile(resdir,'cost_results.csv'));core_write(design,fullfile(resdir,'design_matrix.csv'));
    core_write(scaling,fullfile(resdir,'step_scaling.csv'));
end
