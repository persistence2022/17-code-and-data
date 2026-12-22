function extract_reaction_branches(stageRoot)
addpath(fullfile(stageRoot,'code'),fullfile(stageRoot,'code','model','pisa_model'));
formal=fullfile(stageRoot,'results','core','formal');
files=dir(fullfile(formal,'solutions','S*.mat'));rows=struct([]);summ=struct([]);
for f=1:numel(files)
 t=load(fullfile(files(f).folder,files(f).name));S=t.S;g=t.g;id=erase(string(files(f).name),'.mat');masks=cell(5,1);signs=masks;util=zeros(5,4);
 for k=1:5
  r=S.states{k};c=r.configuration;Ds=c.soil_diameter_m;D=r.beam_diameter_m;a=pisa_assemble(c,D,g(2),g(3));q=r.all_dofs(:,end);
  if c.model=="cowden",stress=a.soil.Su_Pa;else,stress=a.soil.sigma_v_eff_Pa;end
  xp=(a.N*q).*a.soil.G0_Pa./(stress*Ds);xm=(a.T*q).*a.soil.G0_Pa./stress;
  s=a.base_soil;if c.model=="cowden",st=s.Su_Pa;else,st=s.sigma_v_eff_Pa;end
  xh=q(a.base_dofs(1))*s.G0_Pa/(st*Ds);xt=q(a.base_dofs(2))*s.G0_Pa/st;
  mp=saturated(xp,a.parameters.p);mm=saturated(xm,a.parameters.m);mh=saturated(xh,a.base_parameters.H);mt=saturated(xt,a.base_parameters.M);
  masks{k}=[mp;mm;mh;mt];signs{k}=[sign(xp);sign(xm);sign(xh);sign(xt)];
  [yp,~]=pisa_conic(xp,a.parameters.p);[ym,~]=pisa_conic(xm,a.parameters.m);[yh,~]=pisa_conic(xh,a.base_parameters.H);[yt,~]=pisa_conic(xt,a.base_parameters.M);
  util(k,:)=[max(abs(yp)./a.parameters.p.yu),max(abs(ym)./a.parameters.m.yu),abs(yh)/a.base_parameters.H.yu,abs(yt)/a.base_parameters.M.yu];
  rows=[rows;struct('path_id',id,'path_s',(k-1)/4,'p_saturated_points',sum(mp),'m_saturated_points',sum(mm),'H_saturated',mh,'M_saturated',mt,...
   'p_max_mobilization',util(k,1),'m_max_mobilization',util(k,2),'H_mobilization',util(k,3),'M_mobilization',util(k,4))];
 end
 change=false(size(masks{1}));sg=false(size(change));
 for k=2:5,change=change|(masks{k}~=masks{k-1});sg=sg|(signs{k}~=signs{k-1});end
 summ=[summ;struct('path_id',id,'any_saturation_branch_change',any(change),'changed_saturation_points',sum(change),...
  'any_reaction_sign_change',any(sg),'changed_sign_points',sum(sg),'peak_switch',S.peak_switch)];
end
core_write(rows,fullfile(formal,'reaction_states.csv'));core_write(summ,fullfile(formal,'reaction_path_summary.csv'));

end
function b=saturated(x,a)
limit=a.xu+zeros(size(x));bil=a.n==0;limit(bil)=a.yu(bil)./a.k(bil);b=abs(x)>=limit;
end
