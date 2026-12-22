function run_order_mesh(elements)
folder = fileparts(mfilename('fullpath'));
root = fileparts(folder);
if nargin==0, elements = [40,80,160]; end
assert(all(ismember(elements,[40,80,160])) && numel(unique(elements))==numel(elements));
prior = path;
restore = onCleanup(@() path(prior));
code = fullfile(root,'code');
addpath(code,fullfile(code,'mechanism'),fullfile(code,'model','code'),fullfile(code,'model','pisa_model'));
C = core_config('formal');
in = fullfile(root,'results','core','formal');
design = readtable(fullfile(in,'design_matrix.csv'),'TextType','string');
x = readtable(fullfile(in,'factorial_results.csv'),'TextType','string');
x = sortrows(x(x.quantity=="displacement",:),'path_id');
assert(height(x)==54 && numel(unique(x.path_id))==54 && all(abs(abs(x.diameter_step)-.1)<1e-12));
out = fullfile(folder,'Results');
if ~isfolder(out), mkdir(out); end
for ne = elements(:)'
    C.n_elements = ne;
    answ = zeros(54*16,17);
    for i = 1:height(x)
        r = x(i,:);
        d = design(design.soil_id==r.soil_id & design.geometry_id==r.geometry_id,:);
        assert(height(d)==1 && d.D0_m==r.D0_m && d.L_m==r.L_m && d.h_m==r.h_m);
        cfg = design_config(r.soil_case);
        cfg.n_elements = ne;
        cfg.relative_tolerance = 1e-7;
        cfg.soil_diameter_m = r.D_actual_m;
        cfg.allow_extrapolation = false;
        force = linspace(0,r.H_N,C.load_steps)';
        loading = struct('H_N',force,'M_Nm',-r.h_m*force);
        for mask = 0:15
            cfg.channel_diameters_m = r.D0_m+double(bitget(mask,1:4))*(r.D_actual_m-r.D0_m);
            sol = solve_pisa(cfg,r.D_actual_m,d.wall_m,d.L_m,loading);
            beam = pisa_assemble(cfg,r.D_actual_m,d.wall_m,d.L_m);
            [y,~,depth] = core_outputs(beam,sol.all_dofs(:,end),C);
            q = sol.all_dofs(:,end);
            [exact,zstar,atSample,opposite] = element_maximum(beam,q);
            assert(exact>=y(4)*(1-1e-12));
            res = max(sol.response.relative_residual);
            assert(numel(sol.response.relative_residual)==C.load_steps && isfinite(res) && res<=cfg.relative_tolerance && sol.domain.all_in_domain);
            answ(16*(i-1)+mask+1,:) = [ne,mask,y(:)',depth,exact,zstar,atSample,opposite,res,cfg.relative_tolerance,sol.force_balance_error_N/r.H_N,sol.moment_balance_error_Nm/(r.H_N*r.h_m),sol.domain.all_in_domain,abs(y(1))/r.D_actual_m<=.1];
        end

    end
    assert(all(isfinite(answ),'all'));
    T = array2table(answ,'VariableNames',{'elements','mask','displacement_m','rotation_rad','fixed_moment_Nm','max_moment_Nm','peak_depth_m','endpoint_moment_Nm','endpoint_depth_m','edge_sample_Nm','opposite_sample_Nm','relative_residual','tolerance','force_imbalance','moment_imbalance','parameter_domain','response_range'});
    T = addvars(T,repelem(x.path_id,16,1),'Before',1,'NewVariableNames','path_id');
    core_write(T,fullfile(out,sprintf('Mesh_%d.csv',ne)));
end
end

function [peak,depth,sample,other] = element_maximum(a,q)
n = numel(a.z_m)-1;
h = diff(a.z_m);
v = q(1:2:2*(n+1));
t = q(2:2:2*(n+1));
g = q(2*(n+1)+(1:n));
e = (v(1:n)-v(2:n+1))./h+(t(1:n)+t(2:n+1))/2+g;
pair = a.EI*([1;1]*(diff(t)./h)'+[-6;6]*(e./h)');
[peak,idx] = max(abs(pair(:)));
[edge,k] = ind2sub([2,n],idx);
depth = a.z_m(k+edge-1);
points = reshape(a.EI*pisa_beam_curvature(a,q),4,n);
sample = points(1+3*(edge-1),k);
other = points(4-3*(edge-1),k);
ratio = (1/.8611363115940526-1)/2;
p0 = points(1,:)+ratio*(points(1,:)-points(4,:));
p1 = points(4,:)+ratio*(points(4,:)-points(1,:));
assert(max(abs([p0;p1]-pair),[],'all')<=1e-12*peak);
assert(abs(abs(sample+ratio*(sample-other))-peak)<=1e-12*peak);
end
