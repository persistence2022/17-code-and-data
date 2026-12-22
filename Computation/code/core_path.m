function S=core_path(base,g,H,step,C)
D0=g(1);D=D0*(1+step);t=g(2);L=g(3);h=g(4);delta=D-D0;
loading=struct('H_N',linspace(0,H,C.load_steps)','M_Nm',-h*linspace(0,H,C.load_steps)');
Q=zeros(5,4);G=Q;lam=cell(5,1);src=lam;states=lam;evaltime=zeros(5,1);peak=zeros(5,1);
for k=1:5
 c=base;c.soil_diameter_m=D0+C.path_nodes(k)*delta;c.allow_extrapolation=false;
 r=solve_pisa(c,D,t,L,loading);a=pisa_assemble(c,D,t,L);q=r.all_dofs(:,end);F=zeros(a.ndof,1);F(1:2)=[H;-h*H];
 st=tic;[Qk,E,peak(k)]=core_outputs(a,q,C);[~,J]=pisa_residual(c,a,D,q,F);
 eps=C.derivative_step_ratio*D0;cp=c;cm=c;cp.soil_diameter_m=c.soil_diameter_m+eps;cm.soil_diameter_m=c.soil_diameter_m-eps;
 ap=pisa_assemble(cp,D,t,L);am=pisa_assemble(cm,D,t,L);
 v=(pisa_residual(cp,ap,D,q,F)-pisa_residual(cm,am,D,q,F))/(2*eps);
 lambda=J'\E;Q(k,:)=Qk';G(k,:)=(-lambda'*v)';lam{k}=lambda;src{k}=v;evaltime(k)=toc(st);states{k}=r;
end
S=struct('Q',Q,'G',G,'states',{states},'peak_depth',peak,'derivative_time_s',evaltime);
S.exact=Q(end,:)-Q(1,:);S.T1=Q(1,:)+delta*G(1,:);
S.simpson5=delta*(G(1,:)+4*G(2,:)+2*G(3,:)+4*G(4,:)+G(5,:))/12;
S.simpson3=delta*(G(1,:)+4*G(3,:)+G(5,:))/6;
S.correct=core_correct(c,a,D,states{1}.all_dofs(:,end),F,C);
S.scale=[D,1,abs(H*h),abs(H*h)];
S.source_part=-.5*(lam{end}+lam{1})'*(src{end}-src{1});
S.transfer_part=-.5*(lam{end}-lam{1})'*(src{end}+src{1});
S.cross=[(-lam{1}'*src{1})';(-lam{1}'*src{end})';(-lam{end}'*src{1})';(-lam{end}'*src{end})'];
S.domain=all(cellfun(@(r)r.domain.all_in_domain,states));
S.response_domain=all(abs(Q(:,1))/D<=.1);S.max_residual=max(cellfun(@(r)max(r.response.relative_residual),states));
S.endpoint_runtime_s=states{end}.runtime_seconds;
S.peak_switch=any(abs(peak-peak(1))>1e-12);
S.factorial=[];
if abs(step)==.1
 qmix=zeros(2,4);rt=zeros(2,1);
 for k=1:2
  cc=base;cc.soil_diameter_m=D;
  if k==1,cc.channel_diameters_m=[D D0 D0 D0];else,cc.channel_diameters_m=[D0 D D D];end
  rr=solve_pisa(cc,D,t,L,loading);aa=pisa_assemble(cc,D,t,L);qmix(k,:)=core_outputs(aa,rr.all_dofs(:,end),C)';rt(k)=rr.runtime_seconds;
 end
 S.factorial=struct('Q00',Q(1,:),'Q10',qmix(1,:),'Q01',qmix(2,:),'Q11',Q(end,:),...
 'p_main',qmix(1,:)-Q(1,:),'other_main',qmix(2,:)-Q(1,:),...
 'interaction',Q(end,:)-qmix(1,:)-qmix(2,:)+Q(1,:),'runtime_s',sum(rt));
end
S.fd=[];
if C.do_fd
 c=base;c.soil_diameter_m=D0+.5*delta;eps=C.derivative_step_ratio*D0;
 cp=c;cm=c;cp.soil_diameter_m=c.soil_diameter_m+eps;cm.soil_diameter_m=c.soil_diameter_m-eps;
 rp=solve_pisa(cp,D,t,L,loading);rm=solve_pisa(cm,D,t,L,loading);
 ap=pisa_assemble(cp,D,t,L);am=pisa_assemble(cm,D,t,L);
 qp=core_outputs(ap,rp.all_dofs(:,end),C);qm=core_outputs(am,rm.all_dofs(:,end),C);
 S.fd=(qp-qm)/(2*eps);
end
S.mesh=[];
if C.do_mesh
 qq=zeros(2,4);pp=zeros(2,1);
 for k=1:2
  cc=base;cc.n_elements=C.mesh_elements;cc.soil_diameter_m=D0+(k-1)*delta;
  rr=solve_pisa(cc,D,t,L,loading);aa=pisa_assemble(cc,D,t,L);
  [v,~,pp(k)]=core_outputs(aa,rr.all_dofs(:,end),C);qq(k,:)=v';
 end
 S.mesh=struct('Q80',qq,'peak80',pp);
end
end
