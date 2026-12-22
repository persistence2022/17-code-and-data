function extract_mechanism_profiles(stageRoot)
if nargin<1,stageRoot=fileparts(fileparts(mfilename('fullpath')));end
addpath(fullfile(stageRoot,'code'),fullfile(stageRoot,'code','model','pisa_model'));
formal=fullfile(stageRoot,'results','core','formal');

files=dir(fullfile(formal,'solutions','S*.mat'));profiles=struct([]);balances=struct([]);
for f=1:numel(files)
 id=erase(string(files(f).name),'.mat');tok=sscanf(char(id),'S%d_G%d_H%d_D%d');
 if tok(2)~=3||tok(3)~=3||~ismember(tok(4),[1 4]),continue,end
 z=load(fullfile(files(f).folder,files(f).name));S=z.S;g=z.g;H=z.H;
 for k=1:5
  r=S.states{k};c=r.configuration;Ds=r.soil_diameter_m;D=r.beam_diameter_m;
  a=pisa_assemble(c,D,g(2),g(3));q=r.all_dofs(:,end);F=zeros(a.ndof,1);F(1:2)=[H;-H*g(4)];
  [~,~,o]=pisa_residual(c,a,D,q,F);
  if c.model=="cowden",stress=a.soil.Su_Pa;else,stress=a.soil.sigma_v_eff_Pa;end
  xp=o.w_m.*a.soil.G0_Pa./(stress*Ds);xm=o.theta_rad.*a.soil.G0_Pa./stress;
  yp=pisa_conic(xp,a.parameters.p);ym=pisa_conic(xm,a.parameters.m);
  up=yp./a.parameters.p.yu;um=ym./a.parameters.m.yu;
  for n=1:numel(a.zq_m)
   profiles=[profiles;struct('path_id',id,'soil_id',tok(1),'geometry_id',tok(2),'diameter_step',z.step,...
    'path_s',(k-1)/4,'z_m',a.zq_m(n),'z_over_L',a.zq_m(n)/g(3),'D_actual_m',D,'Ds_m',Ds,'H_N',H,'h_m',g(4),...
    'v_m',o.w_m(n),'theta_rad',o.theta_rad(n),'M_Nm',o.beam_moment_theta_Nm(n),...
    'p_N_per_m',o.p_N_per_m(n),'m_N',o.m_N(n),'p_mobilization',up(n),'m_mobilization',um(n))];
  end
  fp=sum(a.weights.*o.p_N_per_m);mp=sum(a.weights.*a.zq_m.*o.p_N_per_m);mm=sum(a.weights.*o.m_N);
  balances=[balances;struct('path_id',id,'soil_id',tok(1),'diameter_step',z.step,'path_s',(k-1)/4,'H_N',H,'Mext_Nm',-H*g(4),...
   'integral_p_N',fp,'Hb_N',o.Hb_N,'integral_zp_Nm',mp,'integral_m_Nm',mm,'toe_force_moment_Nm',g(3)*o.Hb_N,'Mb_Nm',o.Mb_Nm,...
   'force_closure',abs(fp+o.Hb_N-H)/max(abs(H),1),...
   'moment_closure',abs(mp+mm+g(3)*o.Hb_N+o.Mb_Nm+H*g(4))/max(abs(H*g(4)),1))];
 end
end
core_write(profiles,fullfile(formal,'mechanism_depth_profiles.csv'));
core_write(balances,fullfile(formal,'equilibrium_channel_balances.csv'));

end
