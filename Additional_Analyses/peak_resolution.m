function peak_resolution
here = fileparts(mfilename('fullpath'));
root = fullfile(fileparts(here),'Computation');
prior = path;
restore = onCleanup(@() path(prior));
code = fullfile(root,'code');
addpath(code,fullfile(code,'mechanism'),fullfile(code,'model','code'),fullfile(code,'model','pisa_model'));
C = core_config('formal');
in = fullfile(root,'results','core','formal');
design = readtable(fullfile(in,'design_matrix.csv'),'TextType','string');
x = readtable(fullfile(in,'factorial_results.csv'),'TextType','string');
r = x(x.path_id=="S1_G1_H3_D1" & x.quantity=="displacement",:);
assert(height(r)==1 && r.diameter_step==-0.1 && r.load_fraction==1);
d = design(design.soil_id==r.soil_id & design.geometry_id==r.geometry_id,:);
assert(height(d)==1 && d.D0_m==r.D0_m && d.L_m==r.L_m && d.h_m==r.h_m);
force = linspace(0,r.H_N,C.load_steps)';
loading = struct('H_N',force,'M_Nm',-r.h_m*force);
meshes = [40,60,80,120,160,240,320];
elements = [meshes,meshes];
tolerances = repelem([1e-9,1e-7],numel(meshes));
paired = false(numel(elements),1);
responses = zeros(2*numel(elements),17);
for i = 1:numel(elements)
    C.n_elements = elements(i);
    cfg = design_config(r.soil_case);
    cfg.n_elements = C.n_elements;
    cfg.relative_tolerance = tolerances(i);
    cfg.soil_diameter_m = r.D_actual_m;
    cfg.allow_extrapolation = false;
    beam = pisa_assemble(cfg,r.D_actual_m,d.wall_m,d.L_m);
    for mask = [3,15]
        cfg.channel_diameters_m = r.D0_m+double(bitget(mask,1:4))*(r.D_actual_m-r.D0_m);
        try
            sol = solve_pisa(cfg,r.D_actual_m,d.wall_m,d.L_m,loading);
        catch problem
            if startsWith(problem.message,'Newton line search failed')
                break
            end
            rethrow(problem)
        end
        q = sol.all_dofs(:,end);
        [y,~,depth] = core_outputs(beam,q,C);
        [peak,zstar,atSample,opposite] = element_maximum(beam,q);
        assert(peak>=y(4)*(1-1e-12));
        res = max(sol.response.relative_residual);
        assert(numel(sol.response.relative_residual)==C.load_steps && ...
               isfinite(res) && res<=cfg.relative_tolerance && sol.domain.all_in_domain);
        j = 2*i - (mask==3);
        responses(j,:) = [C.n_elements,mask,y(:)',depth,peak,zstar,atSample,opposite, ...
            res,cfg.relative_tolerance,sol.force_balance_error_N/r.H_N, ...
            sol.moment_balance_error_Nm/(r.H_N*r.h_m),sol.domain.all_in_domain,abs(y(1))/r.D_actual_m<=.1];
        paired(i) = mask==15;
    end
end
responses = responses(repelem(paired,2),:);
assert(~isempty(responses));
assert(all(isfinite(responses),'all'));
names = {'elements','mask','displacement_m','rotation_rad','fixed_moment_Nm','max_moment_Nm', ...
         'peak_depth_m','endpoint_moment_Nm','endpoint_depth_m','edge_sample_Nm','opposite_sample_Nm', ...
         'relative_residual','tolerance','force_imbalance','moment_imbalance','parameter_domain','response_range'};
T = array2table(responses,'VariableNames',names);
T = addvars(T,repelem(r.path_id,height(T),1),'Before',1,'NewVariableNames','path_id');
core_write(T,fullfile(here,'peak_resolution.csv'));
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
