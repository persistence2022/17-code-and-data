function run_h3(mode)
if nargin<1,mode='formal';end
here=fileparts(mfilename('fullpath'));root=fileparts(here);closure=fileparts(root);
basecode=fullfile(closure,'code');
addpath(basecode,fullfile(basecode,'model','pisa_model'),fullfile(basecode,'model','code'));
out=fullfile(root,'results',mode);if ~isfolder(out),mkdir(out);end
C=core_config();C.n_elements=40;C.load_steps=40;
if startsWith(mode,'mesh80'),C.n_elements=80;end
D0s=[5.6 6.7 7.8 8.9];LD=[3.2 3.8 4.4 5.0];multipliers=[.5 1 1.5 2];increments=[-.1 -.05 .05 .1];
soils={'Clay_D2','Sand_D2t_Dr55','Sand_D2t_Dr85'};H0=3.79e6;M0=236.4e6;
if strcmp(mode,'example'),D0s=D0s(1);LD=LD(1);soils=soils(1);multipliers=multipliers(1);increments=[-.1 .1];end
features=struct([]);truth=struct([]);n=0;started=tic;
for g=1:numel(D0s)
 for s=1:numel(soils)
  [base,nom]=design_config(soils{s});base.n_elements=C.n_elements;t=D0s(g)*nom(2)/nom(1);L=LD(g)*D0s(g);
  if strcmp(mode,'mesh80_tol1e8'),base.relative_tolerance=1e-8;end
  for l=1:numel(multipliers)
   H=H0*multipliers(l);M=M0*multipliers(l);loading=struct('H_N',linspace(0,H,40)','M_Nm',-linspace(0,M,40)');
   for d=1:numel(increments)
    n=n+1;D=D0s(g)*(1+increments(d));cf=base;cf.soil_diameter_m=D0s(g);cf.allow_extrapolation=false;
    ct=base;ct.soil_diameter_m=D;ct.allow_extrapolation=false;at=pisa_assemble(ct,D,t,L);F=zeros(at.ndof,1);F(1:2)=[H;-M];
    [frozen,ftime,fstatus]=robust_solve(cf,D,t,L,H,M);
    [check,checktime,tstatus]=robust_solve(ct,D,t,L,H,M);
    Q0=nan(4,1);Qcheck=Q0;refdiff=NaN;
    corrected=struct('Q',nan(4,2),'time_s',[0 0],'warm_time_s',checktime,'warm_linear_solves',NaN,'warm_converged',false);
    if ~isempty(check),Qcheck=core_outputs(at,check.all_dofs(:,end),C);end
    if ~isempty(frozen)
      af=pisa_assemble(cf,D,t,L);q0=frozen.all_dofs(:,end);Q0=core_outputs(af,q0,C);
      corrected=core_correct(ct,at,D,q0,F,C);
      if ~isempty(check)&&corrected.warm_converged
        refdiff=max(abs(corrected.warm_Q-Qcheck)./max(abs(Qcheck),[D;1;M;M]*1e-12));
        assert(refdiff<1e-6,'Reference paths disagree');
      end
    end
    if isempty(check),resid=NaN;else,resid=max(check.response.relative_residual);end
    id=sprintf('G%d_S%d_L%d_D%d',g,s,l,d);
    features=[features;struct('id',string(id),'geometry_id',g,'soil_id',s,'load_id',l,'step_id',d,'D0_m',D0s(g),'D_m',D,'t_m',t,'L_m',L,'H_N',H,'M_Nm',M,'step',increments(d),...
     'v_frozen_m',Q0(1),'theta_frozen_rad',Q0(2),'v_one_m',corrected.Q(1,1),'theta_one_rad',corrected.Q(2,1),'v_two_m',corrected.Q(1,2),'theta_two_rad',corrected.Q(2,2),'frozen_s',ftime,'two_step_s',corrected.time_s(2),'frozen_status',string(fstatus))];
    truth=[truth;struct('id',string(id),'geometry_id',g,'v_ref_m',Qcheck(1),'theta_ref_rad',Qcheck(2),'max_moment_Nm',Qcheck(4),'warm_s',corrected.warm_time_s,'warm_linear_solves',corrected.warm_linear_solves,'warm_converged',corrected.warm_converged,'reference_difference',refdiff,'response_range',abs(Qcheck(1))/D<=.1,'relative_residual',resid,'reference_status',string(tstatus),'target_from_zero_s',checktime)];
   end
  end
 end
end
core_write(features,fullfile(out,'features.csv'));core_write(truth,fullfile(out,'reference.csv'));
end
function [r,time,status]=robust_solve(c,D,t,L,H,M)
started=tic;r=[];status='failed';
for steps=[40 80 160]
 try
 loading=struct('H_N',linspace(0,H,steps)','M_Nm',-linspace(0,M,steps)');
 r=solve_pisa(c,D,t,L,loading);status=sprintf('converged_%d_steps',steps);break
 catch
 end
end
time=toc(started);
end
