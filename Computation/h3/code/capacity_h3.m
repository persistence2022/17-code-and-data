function capacity_h3()
root=fileparts(fileparts(mfilename('fullpath')));closure=fileparts(root);code=fullfile(closure,'code');addpath(code,fullfile(code,'model','pisa_model'),fullfile(code,'model','code'));
out=fullfile(root,'results','formal');F=readtable(fullfile(out,'features.csv'),TextType='string');R=readtable(fullfile(out,'reference.csv'),TextType='string');
soils={'Clay_D2','Sand_D2t_Dr55','Sand_D2t_Dr85'};rows=struct([]);nodes=struct([]);
for k=1:height(F)
 for ne=[40 80]
  if ne==80&&isfinite(R.v_ref_m(k)),continue,end
  [c,~]=design_config(soils{F.soil_id(k)});c.n_elements=ne;c.soil_diameter_m=F.D_m(k);a=pisa_assemble(c,F.D_m(k),F.t_m(k),F.L_m(k));D=F.D_m(k);
  if c.model=="cowden",stress=a.soil.Su_Pa;sb=a.base_soil.Su_Pa;else,stress=a.soil.sigma_v_eff_Pa;sb=a.base_soil.sigma_v_eff_Pa;end
  pu=stress.*D.*a.parameters.p.yu;
  if c.model=="cowden",mu=stress.*D^2.*a.parameters.m.yu;else,mu=pu.*D.*a.parameters.m.yu;end
  cap=[a.weights.*pu;sb*D^2*a.base_parameters.H.yu];z=[a.zq_m;F.L_m(k)];rotationcap=sum(a.weights.*mu)+sb*D^3*a.base_parameters.M.yu;
  H=F.H_N(k);requested=-F.M_Nm(k);forceok=abs(H)<=sum(cap);
  if forceok
   lower=extreme(z,cap,H,true)-rotationcap;upper=extreme(z,cap,H,false)+rotationcap;
  else,lower=NaN;upper=NaN;end
  tol=1e-10*max([abs(requested) sum(abs(z).*cap) rotationcap 1]);
  excluded=~forceok||requested<lower-tol||requested>upper+tol;
  rows=[rows;struct('id',F.id(k),'elements',ne,'reference_available',isfinite(R.v_ref_m(k)),'force_N',H,'requested_generalized_moment_Nm',requested,'force_bound_N',sum(cap),'lower_moment_Nm',lower,'upper_moment_Nm',upper,'independent_rotation_bound_Nm',rotationcap,'excluded_by_necessary_bound',excluded,'moment_deficit_Nm',max([lower-requested requested-upper 0]))];
  if ~isfinite(R.v_ref_m(k))
   for j=1:numel(z),nodes=[nodes;struct('id',F.id(k),'elements',ne,'node',j,'depth_m',z(j),'force_capacity_N',cap(j),'target_force_N',H,'rotation_capacity_Nm',rotationcap)];end
  end
 end
end
T=struct2table(rows);assert(~any(T.excluded_by_necessary_bound&T.reference_available),'A converged reference violates the necessary equilibrium bound');
writetable(T,fullfile(out,'capacity_bounds.csv'));writetable(struct2table(nodes),fullfile(out,'capacity_bound_inputs.csv'));

end
function value=extreme(z,cap,H,minimize)
[~,order]=sort(z);if ~minimize,order=flipud(order);end
x=-cap;remaining=H+sum(cap);
for j=order'
 allocation=min(2*cap(j),remaining);x(j)=x(j)+allocation;remaining=remaining-allocation;
 if remaining<=eps(max(1,abs(H))),break,end
end
assert(abs(sum(x)-H)<1e-7*max(1,abs(H)));value=sum(z.*x);
end
