function run_shared
out=fileparts(mfilename('fullpath'));comp=fileparts(out);
src=fullfile(comp,'code');
addpath(src,fullfile(src,'model','pisa_model'),fullfile(src,'model','code'));
C=core_config('formal');
v=readtable(fullfile(comp,'results','mechanism','formal','vertex_responses.csv'),'TextType','string');
d=readtable(fullfile(comp,'results','core','formal','design_matrix.csv'),'TextType','string');
r0=v(v.soil_id>1 & v.mask==0 & v.quantity=="displacement",:); assert(height(r0)==36)
rows=struct([]);
for i=1:height(r0)
 r=r0(i,:); g=d(d.soil_id==r.soil_id & d.geometry_id==r.geometry_id,:);
 cfg=design_config(r.soil_case); cfg.n_elements=40; D=r.D_actual_m; cfg.soil_diameter_m=D;
 H=linspace(0,r.H_N,40)'; loading=struct('H_N',H,'M_Nm',-H*r.h_m);
 for mask=[1 2 5 6 9 10 13 14]
   cfg.shared=true; cfg.channel_diameters_m=r.D0_m+double(bitget(mask,1:4))*(D-r.D0_m);
   sol=solve_pisa(cfg,D,g.wall_m,r.L_m,loading); a=pisa_assemble(cfg,D,g.wall_m,r.L_m);
   [Q,~,peak]=core_outputs(a,sol.all_dofs(:,end),C);
   rows=[rows;struct('path_id',r.path_id,'mask',mask,'displacement',Q(1),...
    'rotation',Q(2),'fixed_moment',Q(3),'max_moment',Q(4),'peak_z',peak,...
    'max_residual',max(sol.response.relative_residual))];
 end
end
core_write(rows,fullfile(out,'shared_states.csv'));
end
