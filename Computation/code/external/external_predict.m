function P=external_predict(meta,H,Gref,ne,nu,kappa)
if nargin<4,ne=40;end
if nargin<5,nu=.30;end
if nargin<6,kappa=.50;end
cfg=external_model(Gref,ne,nu,kappa);D=meta.D_m;t=(D-meta.d_m)/2;L=meta.L_m;h=meta.h_m;
n=numel(H);P=struct('u',nan(n,1),'v0',nan(n,1),'theta0',nan(n,1),...
 'relative_residual',nan(n,1),'runtime_s',zeros(n,1),'status',repmat("not_run",n,1),...
 'message',strings(n,1),'profiles',{cell(n,1)});
try,a=pisa_assemble(cfg,D,t,L);catch ME,P.status(:)="model_not_admissible";P.message(:)=string(ME.message);return,end
for j=1:n
 timer=tic;
 try
  ll=struct('H_N',linspace(0,H(j),40)','M_Nm',-h*linspace(0,H(j),40)');
  r=solve_pisa(cfg,D,t,L,ll);P.v0(j)=r.response.head_w_m(end);P.theta0(j)=r.response.head_theta_rad(end);
  P.u(j)=P.v0(j)-h*P.theta0(j)+H(j)*h^3/(3*a.EI)+H(j)*h/a.GA;
  P.relative_residual(j)=max(r.response.relative_residual);P.status(j)="ok";P.profiles{j}=r.profile;
 catch ME,P.status(j)="solver_failed";P.message(j)=string(ME.message);
 end
 P.runtime_s(j)=toc(timer);
end
end
