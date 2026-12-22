function summary = check_peak_resolution(mode)
if nargin==0, mode="refine"; end
assert(ismember(string(mode),["read_mesh","refine"]));
folder=fileparts(mfilename('fullpath'));
root=fileparts(folder);
prior=path;
restore=onCleanup(@() path(prior));
code=fullfile(root,'code');
addpath(code,fullfile(code,'mechanism'),fullfile(code,'model','code'),fullfile(code,'model','pisa_model'));
src=fullfile(root,'results','core','formal');
output=fullfile(folder,'Results');
if ~isfolder(output),mkdir(output);end
trials=fullfile(output,'Peak_resolution.csv');
matrix=readtable(fullfile(src,'factorial_results.csv'),'TextType','string');
r=matrix(matrix.path_id=="S1_G3_H3_D1" & matrix.quantity=="max_moment",:);
d=readtable(fullfile(src,'design_matrix.csv'),'TextType','string');
d=d(d.soil_id==r.soil_id & d.geometry_id==r.geometry_id,:);
assert(height(r)==1 && height(d)==1 && r.diameter_step==-.1 && r.load_fraction==1);
steps=[40 80 160];tol=1e-8;ne=80;
if string(mode)=="refine"
    values=zeros(16*numel(steps),8);
    cfg=design_config(r.soil_case);
    cfg.n_elements=ne;
    cfg.relative_tolerance=tol;
    cfg.soil_diameter_m=r.D_actual_m;
    cfg.allow_extrapolation=false;
    for i=1:numel(steps)
        H=linspace(0,r.H_N,steps(i))';
        loading=struct('H_N',H,'M_Nm',-r.h_m*H);
        for mask=0:15
            cfg.channel_diameters_m=r.D0_m+double(bitget(mask,1:4))*(r.D_actual_m-r.D0_m);
            sol=solve_pisa(cfg,r.D_actual_m,d.wall_m,d.L_m,loading);
            sys=pisa_assemble(cfg,r.D_actual_m,d.wall_m,d.L_m);
            q=sol.all_dofs(:,end);
            m=reshape(sys.EI*pisa_beam_curvature(sys,q),4,ne);
            x=[-.8611363115940526;-.3399810435848563;.3399810435848563;.8611363115940526];
            basis=[ones(4,1),x];
            coef=basis\m;
            assert(max(abs(basis*coef-m),[],'all')<1e-11*max(abs(m),[],'all'));
            M=[1 -1;1 1]*coef;
            residual=max(sol.response.relative_residual);
            assert(numel(sol.response.relative_residual)==steps(i) && residual<=tol && sol.domain.all_in_domain);
            values((i-1)*16+mask+1,:)=[steps(i),ne,mask,tol,residual,max(abs(m),[],'all'),max(abs(M),[],'all'),abs(q(1))/r.D_actual_m];
        end
    end
    assert(all(isfinite(values),'all'));
    T=array2table(values,'VariableNames',{'load_levels','elements','mask','tolerance','relative_residual','sampled_Nm','elementwise_Nm','displacement_ratio'});
    T=addvars(T,repmat(r.path_id,height(T),1),'Before',1,'NewVariableNames','path_id');
    core_write(T,trials);
end
T=readtable(trials,'TextType','string');
assert(height(T)==48 && all(T.elements==ne & T.tolerance==tol & T.path_id==r.path_id));
assert(all(T.relative_residual<=tol & T.sampled_Nm<=T.elementwise_Nm));
summary=table;
ch=["p","m","Hb","Mb"];
for i=1:numel(steps)
    z=sortrows(T(T.load_levels==steps(i),:),'mask');
    assert(isequal(z.mask,(0:15)'));
    [a,l1,~,u]=order_effects(z.sampled_Nm);
    [b,l2,~,v]=order_effects(z.elementwise_Nm);
    rate=@(c)100*(abs(c(1))-abs(c(2)))/sum(abs(c));
    rec=table(r.path_id,steps(i),max(z.relative_residual),ch(l1),ch(l2),rate(a),rate(b),sum(u~=v), ...
        'VariableNames',{'path_id','load_levels','maximum_residual','sampled_leader','elementwise_leader','sampled_p_minus_m_pp','elementwise_p_minus_m_pp','changed_orders'});
    summary=[summary;rec];
end
core_write(summary,fullfile(output,'Peak_resolution_summary.csv'));
common=readtable(fullfile(output,'Mesh_80.csv'),'TextType','string');
z=sortrows(common(common.path_id==r.path_id,:),'mask');
assert(isequal(z.mask,(0:15)'));
pair=compare_pair(z.max_moment_Nm,z.endpoint_moment_Nm,40,z.tolerance(1));
for i=1:numel(steps)
    z=sortrows(T(T.load_levels==steps(i),:),'mask');
    pair=[pair;compare_pair(z.sampled_Nm,z.elementwise_Nm,steps(i),tol)];
end
pair=addvars(pair,repmat(r.path_id,height(pair),1),'Before',1,'NewVariableNames','path_id');
core_write(pair,fullfile(output,'Peak_pair_weights.csv'));

end

function T=compare_pair(x,y,levels,tol)
a=order_effects(x);
b=order_effects(y);
assert(all(a(1:2)>0) && all(b(1:2)>0));
base=[0;4;8;12];
w=[2;1;1;2]/6;
ep=y(2+base)-x(2+base);
em=y(3+base)-x(3+base);
shift=w.*(ep-em);
gap=[a(1)-a(2),b(1)-b(2)];
assert(abs(sum(shift)-diff(gap))<1e-12*max(abs(y)));
T=table(repmat(levels,4,1),repmat(tol,4,1),base,base+1,base+2,w,ep,em,shift,repmat(gap(1),4,1),repmat(gap(2),4,1), ...
    'VariableNames',{'load_levels','tolerance','base_mask','p_mask','m_mask','weight','p_increment_Nm','m_increment_Nm','weighted_gap_shift_Nm','sampled_gap_Nm','elementwise_gap_Nm'});
end
