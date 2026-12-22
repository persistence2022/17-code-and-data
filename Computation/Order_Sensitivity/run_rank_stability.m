function result = run_rank_stability
folder = fileparts(mfilename('fullpath'));
root = fileparts(folder);
prior = path;
restore = onCleanup(@() path(prior));
addpath(fullfile(root,'code'));
out = fullfile(folder,'Results');
T = readtable(fullfile(root,'results','mechanism','formal','vertex_responses.csv'),'TextType','string');
ids = unique(T.path_id);
assert(height(T)==3456 && numel(ids)==54);
quantities = ["displacement","rotation","fixed_moment","max_moment"];
units = ["m","rad","N m","N m"];
cols = ["displacement_m","rotation_rad","fixed_moment_Nm","max_moment_Nm"];
A = zeros(4,16);
for j=1:4
    for m=0:15
        inside = bitget(m,j);
        n = sum(bitget(m,1:4))-inside;
        A(j,m+1) = (2*inside-1)/(4*nchoosek(3,n));
    end
end
assert(max(abs(A*ones(16,1)))<1e-14);
for p=1:3
    for k=p+1:4
        assert(abs(sum(max(A(p,:)-A(k,:),0))-1)<1e-14);
        assert(abs(sum(max(A(p,:)+A(k,:),0))-4/3)<1e-14);
    end
end
Y = zeros(16,4,54);
keep = false(54,1);
for i=1:54
    for j=1:4
        z = sortrows(T(T.path_id==ids(i) & T.quantity==quantities(j),:),'mask');
        assert(isequal(z.mask,(0:15)'));
        Y(:,j,i) = z.response;
    end
    keep(i) = all(z.response_range);
end
detail = cell(54,3,6);
grids = [40,80,160];
for g=1:3
    ne = grids(g);
    mesh = readtable(fullfile(out,sprintf('Mesh_%d.csv',ne)),'TextType','string');
    assert(height(mesh)==864 && all(mesh.elements==ne));
    for i=1:54
        z = sortrows(mesh(mesh.path_id==ids(i),:),'mask');
        assert(isequal(z.mask,(0:15)'));
        for j=1:6
            k = min(j,4);
            if j<=4
                reference = Y(:,k,i);
                perturbed = z.(cols(k));
                test = "primary_to_mesh";
            elseif j==5
                reference = z.max_moment_Nm;
                perturbed = z.endpoint_moment_Nm;
                test = "sample_to_endpoint";
            else
                reference = Y(:,k,i);
                perturbed = z.endpoint_moment_Nm;
                test = "primary_to_endpoint";
            end
            row = assess(reference,perturbed,A);
            row.elements = ne;
            row.comparison = test;
            row.path_id = ids(i);
            row.quantity = quantities(k);
            row.unit = units(k);
            row.primary_in_range = double(keep(i));
            detail{i,g,j} = row;
        end
    end
end
result = sortrows(struct2table(vertcat(detail{:})),{'comparison','elements','path_id','quantity'});
assert(height(result)==972 && ~any(result.certified & result.leader_changed));
core_write(result,fullfile(out,'Rank_stability.csv'));
end

function row = assess(x,y,A)
names = ["p","m","Hb","Mb"];
p = A*x;
q = A*y;
[~,h] = max(abs(p));
[~,j] = max(abs(q));
[ph,leader] = order_effects(x);
assert(max(abs(ph'-p))<1e-12*max(abs(x)) && leader==h);
r = inf;
for k = setdiff(1:4,h)
    for s = [-1,1]
        w = A(h,:)+s*A(k,:);
        mass = sum(max(w,0));
        dist = abs(p(h)+s*p(k))/mass;
        if dist<r
            r = dist;
            other = k;
            signChoice = s;
            direction = -sign(p(h)+s*p(k))*double(w'>0);
        end
    end
end
assert(isfinite(r) && r>0);
d = y-x;
osc = max(d)-min(d);
boundary = A*(x+r*direction);
assert(abs(boundary(h)+signChoice*boundary(other))<1e-12*max(abs(x)));
assert(max(abs(boundary))<=abs(boundary(h))+1e-12*max(abs(x)));
assert(osc>=r || h==j);
row = struct('leader',names(h),'challenger',names(other),'tie_sign',signChoice,'radius',r, ...
    'oscillation',osc,'ratio',osc/r,'certified',double(osc<r),'perturbed_leader',names(j),'leader_changed',double(h~=j));
end
