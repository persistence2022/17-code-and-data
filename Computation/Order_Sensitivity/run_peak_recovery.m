function S = run_peak_recovery
folder = fileparts(mfilename('fullpath'));
root = fileparts(folder);
prior = path;
restore = onCleanup(@() path(prior));
addpath(fullfile(root,'code'));
out = fullfile(folder,'Results');
cols = ["p","m","Hb","Mb"];
S = table;
for ne = [40,80,160]
    T = readtable(fullfile(out,sprintf('Mesh_%d.csv',ne)),'TextType','string');
    ids = unique(T.path_id);
    assert(height(T)==864 && numel(ids)==54 && all(T.elements==ne));
    assert(all(abs(T.endpoint_moment_Nm-abs(T.edge_sample_Nm+(1/.8611363115940526-1)/2*(T.edge_sample_Nm-T.opposite_sample_Nm)))<=1e-12*T.endpoint_moment_Nm));
    assert(all(T.endpoint_moment_Nm>=T.max_moment_Nm*(1-1e-12)));
    for i=1:numel(ids)
        z = sortrows(T(T.path_id==ids(i),:),'mask');
        assert(isequal(z.mask,(0:15)'));
        [~,kd,~,ld] = order_effects(z.displacement_m);
        [p1,k1,~,l1,g1] = order_effects(z.max_moment_Nm);
        [p2,k2,~,l2,g2] = order_effects(z.endpoint_moment_Nm);
        row = table(ne,ids(i),double(all(z.response_range)),cols(kd),cols(k1),cols(k2), ...
          sum(l1~=l2),sum(l1==k1),sum(l2==k2),sum(ld~=l1),sum(ld~=l2),min(g1),min(g2), ...
          max((z.endpoint_moment_Nm-z.max_moment_Nm)./z.endpoint_moment_Nm), ...
          'VariableNames',{'elements','path_id','all_states_in_range','displacement_leader','sampled_leader','endpoint_leader', ...
          'order_disagreements','sampled_unanimity_count','endpoint_unanimity_count','sampled_switch_count','endpoint_switch_count', ...
          'min_sampled_gap_over_scale','min_endpoint_gap_over_scale','max_sample_deficit_fraction'});
        for k=1:4
            row.("sampled_phi_"+cols(k)+"_Nm") = p1(k);
            row.("endpoint_phi_"+cols(k)+"_Nm") = p2(k);
        end
        S = [S;row];
    end
end
core_write(S,fullfile(out,'Peak_recovery.csv'));
end
