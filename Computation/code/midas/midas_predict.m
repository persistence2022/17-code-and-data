function P=midas_predict(meta,H,Gref,exponent,lawD,ne,nu,kappa)
if nargin<6,ne=40;end
if nargin<7,nu=.3;end
if nargin<8,kappa=.5;end
cfg=midas_model(meta,Gref,exponent,lawD,ne);cfg.nu=nu;cfg.shear_factor=kappa;
H=H(:);n=numel(H);P=struct('lvdt1',nan(n,1),'lvdt2',nan(n,1),'v0',nan(n,1),'section_theta_rad',nan(n,1),'observed_rotation_deg',nan(n,1),...
 'residual',nan(n,1),'runtime_s',zeros(n,1),'status',repmat("not_run",n,1),'message',strings(n,1),...
 'domain',false(n,1),'response_range',false(n,1),'load_steps',zeros(n,1),'profiles',{cell(n,1)},'states',{cell(n,1)});
try,a=pisa_assemble(cfg,meta.D_m,meta.t_m,meta.L_m);catch ME,P.status(:)="coefficient_inadmissible";P.message(:)=string(ME.message);return,end
P.EI=a.EI;P.GA=a.GA;
for j=1:n
 timer=tic;
 for ns=[40 80 160]
  try
   load=struct('H_N',linspace(0,H(j),ns)','M_Nm',-meta.h_m*linspace(0,H(j),ns)');
   r=solve_pisa(cfg,meta.D_m,meta.t_m,meta.L_m,load);v=r.response.head_w_m(end);th=r.response.head_theta_rad(end);
   P.v0(j)=v;P.section_theta_rad(j)=th;P.observed_rotation_deg(j)=rad2deg(-th+H(j)/a.GA);
   P.lvdt1(j)=midas_sensor(v,th,H(j),meta.h_m,meta.a1_m,a.EI,a.GA);P.lvdt2(j)=midas_sensor(v,th,H(j),meta.h_m,meta.a2_m,a.EI,a.GA);
   P.residual(j)=max(r.response.relative_residual);P.domain(j)=r.domain.all_in_domain;P.response_range(j)=abs(v)/meta.D_m<=.1;
   P.status(j)="ok";P.message(j)="";P.profiles{j}=r.profile;
   P.states{j}=struct('q',r.all_dofs(:,end),'D',meta.D_m,'L',meta.L_m,'ne',ne,'EI',a.EI);
   P.load_steps(j)=ns;break
  catch ME,P.status(j)="solver_failed";P.message(j)=string(ME.message);P.load_steps(j)=ns;
  end
 end
 P.runtime_s(j)=toc(timer);
end
end
