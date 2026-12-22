function result = run_reaction_shares(inputRoot)
base = fileparts(mfilename('fullpath'));
if nargin == 0
    inputRoot = fullfile(fileparts(base),'results');
end
mechanism = fullfile(inputRoot,'mechanism','formal');
vertices = readtable(fullfile(mechanism,'vertex_responses.csv'),'TextType','string');
allocations = readtable(fullfile(mechanism,'channel_allocation.csv'),'TextType','string');
balances = readtable(fullfile(inputRoot,'core','formal','equilibrium_channel_balances.csv'),'TextType','string');
laws = ["p","m","Hb","Mb"];
quantities = ["displacement","rotation","fixed_moment","max_moment"];
paths = unique(vertices.path_id);
assert(numel(paths)==54 && height(vertices)==16*4*54 && height(allocations)==4*4*54);
assert(all(isfinite(vertices.response)) && all(vertices.relative_residual<1e-9));
orders = perms(1:4);
weights = 2.^(0:3);
index = 1+[zeros(24,1),cumsum(weights(orders),2)];
names = {'path_id','soil_id','soil_case','geometry_id','load_fraction','diameter_step','D0_m','D_actual_m','L_m','h_m','H_N'};
metadata = unique(vertices(:,names),'rows');
metadata = sortrows(metadata,'path_id');
assert(isequal(metadata.path_id,paths));
assert(isequal(sortrows(unique(allocations(:,names),'rows'),'path_id'),metadata));
assert(all(abs(metadata.D_actual_m./metadata.D0_m-1-metadata.diameter_step)<1e-12));
assert(all(abs(abs(metadata.diameter_step)-0.1)<1e-12));
dominance = metadata;
parts = cell(4,1);
for j = 1:4
    label = quantities(j);
    source = vertices(vertices.quantity==label,:);
    retained = allocations(allocations.quantity==label,:);
    t = metadata;
    t.quantity = repmat(label,height(t),1);
    t.unit = strings(height(t),1);
    raw = zeros(height(t),4);
    endpoints = zeros(height(t),2);
    for i = 1:height(t)
        v = source(source.path_id==paths(i),:);
        a = retained(retained.path_id==paths(i),:);
        flags = v{:,{'update_p','update_m','update_Hb','update_Mb'}};
        assert(all(ismember(flags,[0 1]),'all'));
        code = flags*weights';
        assert(isequal(sort(code),(0:15)'));
        y = zeros(16,1);
        y(1+code) = v.response;
        assert(numel(unique(v.unit))==1 && all(a.unit==v.unit(1)));
        t.unit(i) = v.unit(1);
        steps = diff(y(index),1,2);
        for k = 1:4
            raw(i,k) = mean(steps(orders==k));
            saved = a.allocation(a.channel==laws(k));
            assert(isscalar(saved) && abs(raw(i,k)-saved)<=1e-12*max(abs(y)));
        end
        assert(abs(sum(raw(i,:))-(y(16)-y(1)))<=1e-12*max(abs(y)));
        endpoints(i,:) = [y(1),y(16)];
    end
    t.frozen_output = endpoints(:,1);
    t.updated_output = endpoints(:,2);
    t.total_change = endpoints(:,2)-endpoints(:,1);
    t.absolute_allocation_sum = sum(abs(raw),2);
    assert(all(t.absolute_allocation_sum>0));
    shares = 100*abs(raw)./t.absolute_allocation_sum;
    for k = 1:4
        t.("allocation_"+laws(k)) = raw(:,k);
        t.("abs_alloc_"+laws(k)+"_pct") = shares(:,k);
    end
    [ranked,ord] = sort(shares,2,'descend');
    t.dominant_update = reshape(laws(ord(:,1)),[],1);
    t.lead_pp = ranked(:,1)-ranked(:,2);
    assert(all(t.lead_pp>1e-9));
    dominance.(label+"_leader") = t.dominant_update;
    dominance.(label+"_lead_pp") = t.lead_pp;
    parts{j} = t;
end
dominance.displacement_peak_differ = double(dominance.displacement_leader~=dominance.max_moment_leader);
full = sortrows(vertcat(parts{:}),{'path_id','quantity'});
selected = full.geometry_id==3 & full.load_fraction==1;
matched = full(selected,:);
b = balances(balances.path_s==1,:);
assert(height(b)==6 && height(matched)==24 && numel(unique(b.path_id))==6);
[found,order] = ismember(matched.path_id,b.path_id);
assert(all(found));
b = b(order,:);
assert(all(b.soil_id==matched.soil_id & b.diameter_step==matched.diameter_step));
assert(all(abs(b.H_N./matched.H_N-1)<1e-12));
assert(all(abs(b.Mext_Nm./(matched.H_N.*matched.h_m)+1)<1e-12));
moments = b{:,{'integral_zp_Nm','integral_m_Nm','toe_force_moment_Nm','Mb_Nm'}};
signed = 100*moments./b.Mext_Nm;
assert(all(abs(sum(signed,2)-100)<1e-6));
matched.applied_moment_Nm = b.Mext_Nm;
for k = 1:4
    matched.("moment_share_"+laws(k)+"_pct") = signed(:,k);
end
[~,idx] = max(abs(signed),[],2);
matched.dominant_moment = reshape(laws(idx),[],1);
folder = fullfile(base,'Results');
if ~isfolder(folder)
    mkdir(folder);
end
writeScientificTable(full,fullfile(folder,'Allocation_Comparison.csv'));
writeScientificTable(dominance,fullfile(folder,'Update_Dominance.csv'));
writeScientificTable(matched,fullfile(folder,'Matched_Reaction_Shares.csv'));
result = struct('allocation',full,'dominance',dominance,'matched',matched);
end

function writeScientificTable(t,path)
s = t;
for j = 1:width(t)
    name = t.Properties.VariableNames{j};
    v = t.(name);
    if isnumeric(v)
        assert(all(isfinite(v)));
        s.(name) = compose('%.17g',v);
    end
end
writetable(s,path,'QuoteStrings',false,'Encoding','UTF-8');
end
