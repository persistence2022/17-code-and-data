function L = run_decision_loss
folder = fileparts(mfilename('fullpath'));
root = fileparts(folder);
prior = path;
restore = onCleanup(@() path(prior));
addpath(fullfile(root,'code'));
out = fullfile(folder,'Results');
T = readtable(fullfile(out,'Joint_targets.csv'),'TextType','string');
K = readtable(fullfile(out,'Paired_contrasts.csv'),'TextType','string');
K = K(K.criterion=="joint",:);
assert(height(T)==54 && height(K)==11);
assert(height(unique(T(:,{'test_id','target_index'}),'rows'))==54);
assert(isequal(isfinite(T.M1_utilisation),logical(T.paired)));
assert(all(isfinite(T.M0_utilisation) & isfinite(T.observed_utilisation)));
assert(all(T.observed_pass==(T.observed_utilisation<1)));
fa = false(height(T),2);
fr = fa;
ab = fa;
for j=1:2
    v = T.("M"+string(j-1)+"_utilisation");
    fa(:,j) = v<1 & T.observed_pass==0;
    fr(:,j) = v>=1 & isfinite(v) & T.observed_pass==1;
    ab(:,j) = ~isfinite(v);
    assert(isequal(fa(:,j),T.("M"+string(j-1)+"_outcome")=="FA"));
    assert(isequal(fr(:,j),T.("M"+string(j-1)+"_outcome")=="FR"));
end
L = table;
for i = 1:height(K)
    use = true(height(T),1);
    switch K.omit_type(i)
        case "configuration"
            use = T.test_id~=K.omit_id(i);
        case "date"
            use = T.date_group~=K.omit_id(i);
        otherwise
            assert(K.omit_type(i)=="none");
    end
    for scope = ["paired","planned"]
        pick = use & (scope=="planned" | logical(T.paired));
        counts = [sum(fa(pick,:)),sum(fr(pick,:)),sum(ab(pick,:))];
        if scope=="paired"
            assert(isequal(counts,[K.M0_FA(i),K.M1_FA(i),K.M0_FR(i),K.M1_FR(i),0,0]));
        end
        r = table(scope,K.omit_type(i),K.omit_id(i),sum(pick),'VariableNames',{'scope','omit_type','omit_id','targets'});
        r = [r,array2table(counts,'VariableNames',{'M0_FA','M1_FA','M0_FR','M1_FR','M0_abstain','M1_abstain'})];
        r.avoided_FA = r.M0_FA-r.M1_FA;
        r.added_FR = r.M1_FR-r.M0_FR;
        r.added_abstentions = r.M1_abstain-r.M0_abstain;
        for frCost = [0,1,8,11,12]
            for aCost = [0,0.5,1,2]
                delta = sum([1,frCost,aCost].*(counts(1:2:end)-counts(2:2:end)));
                assert(delta==r.avoided_FA-frCost*r.added_FR-aCost*r.added_abstentions);
            end
        end
        L = [L;r];
    end
end
core_write(L,fullfile(out,'Decision_loss.csv'));
end
