function summary = run_order_sensitivity(includeMeshes)
if nargin==0, includeMeshes = false; end
folder = fileparts(mfilename('fullpath'));
root = fileparts(folder);
prior = path;
restore = onCleanup(@() path(prior));
addpath(fullfile(root,'code'),fullfile(root,'code','mechanism'));
check_order_effects;
in = fullfile(root,'results','mechanism','formal');
out = fullfile(folder,'Results');
if ~isfolder(out), mkdir(out); end
v = readtable(fullfile(in,'vertex_responses.csv'),'TextType','string');
a = readtable(fullfile(in,'channel_allocation.csv'),'TextType','string');
names = {'path_id','soil_id','geometry_id','load_fraction','diameter_step','D0_m','D_actual_m','H_N'};
t = sortrows(unique(v(:,names),'rows'),'path_id');
assert(height(t)==54 && numel(unique(t.path_id))==54 && height(v)==3456 && height(a)==864);
assert(all(isfinite(v.response)) && all(v.parameter_domain==1) && all(v.relative_residual<=1e-9));
assert(isequal(v{:,{'update_p','update_m','update_Hb','update_Mb'}}*[1;2;4;8],v.mask));
quantities = ["displacement","rotation","fixed_moment","max_moment"];
units = ["m","rad","N m","N m"];
labels = ["p","m","Hb","Mb"];
cols = ["displacement_m","rotation_rad","fixed_moment_Nm","max_moment_Nm"];
grids = 0;
if includeMeshes, grids = [0,40,80,160]; end
summaries = cell(numel(grids),1);
metrics = cell(numel(grids),1);
allY = zeros(16,4,54,numel(grids));
for g = 1:numel(grids)
    ne = grids(g);
    if ne>0
        z = readtable(fullfile(out,sprintf('Mesh_%d.csv',ne)),'TextType','string');
        assert(height(z)==864 && all(z.parameter_domain==1) && all(z.elements==ne));
        assert(all(z.tolerance==1e-7) && all(z.relative_residual<=z.tolerance));
    end
    counts = zeros(54,4);
    combined = zeros(54,3);
    leaders = zeros(54,4);
    covers = zeros(54,2);
    blocks = cell(54,4);
    for i = 1:54
        id = t.path_id(i);
        Y = zeros(16,4);
        if ne>0
            source = sortrows(z(z.path_id==id,:),'mask');
            assert(isequal(source.mask,(0:15)'));
            Y = source{:,cols};
        else
            for j = 1:4
                source = sortrows(v(v.path_id==id & v.quantity==quantities(j),:),'mask');
                assert(isequal(source.mask,(0:15)') && all(source.unit==units(j)));
                Y(:,j) = source.response;
            end
        end
        inside = abs(Y(:,1))/t.D_actual_m(i)<=0.1;
        assert(isequal(double(inside),double(source.response_range)));
        covers(i,:) = [all(inside),inside(end)];
        allY(:,:,i,g) = Y;
        [~,viaContrasts] = channel_contrasts(Y);
        seq = zeros(24,4);
        for j = 1:4
            y = Y(:,j);
            [phi,head,margins,seq(:,j),gap,p] = order_effects(y);
            assert(max(abs(phi-viaContrasts(:,j)'))<=1e-12*max(abs(y)));
            if ne==0
                for k = 1:4
                    target = a.allocation(a.path_id==id & a.quantity==quantities(j) & a.channel==labels(k));
                    assert(isscalar(target) && abs(phi(k)-target)<=1e-12*max(abs(y)));
                end
            end
            leaders(i,j) = head;
            counts(i,j) = sum(seq(:,j)==head);
            u = table(repmat(id,24,1),repmat(quantities(j),24,1),repmat(units(j),24,1),join(labels(p),"-",2), ...
                reshape(labels(seq(:,j)),[],1),repmat(labels(head),24,1),gap,'VariableNames', ...
                {'path_id','quantity','unit','update_order','order_leader','allocation_leader','gap_over_scale'});
            for k=1:4, u.("marginal_"+labels(k)) = margins(:,k); end
            blocks{i,j} = u;
        end
        combined(i,:) = [sum(seq(:,1)~=seq(:,4)),sum(seq(:,1)==1 & seq(:,4)==2),sum(all(seq(:,[1,4])==leaders(i,[1,4]),2))];
    end
    s = t;
    s.all_states_in_range = covers(:,1);
    s.updated_in_range = covers(:,2);
    for j=1:4
        s.(quantities(j)+"_leader") = reshape(labels(leaders(:,j)),[],1);
        s.(quantities(j)+"_orders") = counts(:,j);
    end
    s.switch_orders = combined(:,1);
    s.pm_orders = combined(:,2);
    s.both_orders = combined(:,3);
    raw = sortrows(vertcat(blocks{:}),{'path_id','quantity','update_order'});
    if ne==0
        summary = s;
        ref = raw;
        core_write(s,fullfile(out,'Order_stability.csv'));
        core_write(raw,fullfile(out,'Order_effects.csv'));
    else
        assert(isequal(ref(:,1:4),raw(:,1:4)));
        s = addvars(s,repmat(ne,height(s),1),'Before',1,'NewVariableNames','elements');
        summaries{g} = s;
    end
    tol = 1e-9;
    if ne>0, tol = 1e-7; end
    m = table;
    for j = 1:4
        pick = raw.quantity==quantities(j);
        r = table(max(40,ne),tol,quantities(j),sum(counts(:,j)==24),sum(raw.order_leader(pick)~=ref.order_leader(pick)), ...
             sum(s.(quantities(j)+"_leader")~=summary.(quantities(j)+"_leader")),min(raw.gap_over_scale(pick)), ...
             'VariableNames',{'elements','tolerance','quantity','unanimous_cases','order_disagreements','allocation_disagreements','min_gap_over_scale'});
        refY = allY(:,j,:,1);
        curY = allY(:,j,:,g);
        r.max_scaled_deviation_from_primary = max(abs(curY-refY)./max(abs(refY),[],1),[],'all');
        if ne>0
            prevY = allY(:,j,:,g-1);
            r.max_scaled_deviation_from_previous = max(abs(curY-prevY)./max(abs(prevY),[],1),[],'all');
        else
            r.max_scaled_deviation_from_previous = 0;
        end
        m = [m;r];
    end
    metrics{g} = m;
end
if includeMeshes
    core_write(vertcat(summaries{2:end}),fullfile(out,'Mesh_stability.csv'));
    core_write(vertcat(metrics{:}),fullfile(out,'Mesh_comparison.csv'));
end
end
