function result = run_screening_contrasts(inputFile)
base = fileparts(mfilename('fullpath'));
if nargin == 0
    inputFile = fullfile(fileparts(base),'h3','results','physical','physical_decisions.csv');
end
options = detectImportOptions(inputFile,'TextType','string');
options = setvartype(options,{'test_id','batch','model','criterion','source_status'},'string');
data = readtable(inputFile,options);
assert(height(data)==324 && all(ismember(data.model,["M0","M1"])));
limit = [0.2,deg2rad(0.5)];
tests = ["M1","M2","M3","M7","M9","M10"];
dates = ["01-07-2022","03-03-2022","24-08-2022","29-04-2022"];
sequence = [1,1,4,2,3,1];
summaries = cell(3,1);
for j = 1:3
    criteria = ["joint","displacement","rotation"];
    criterion = criteria(j);
    first = pairedRows(data,criterion,"M0",tests,dates,sequence);
    second = pairedRows(data,criterion,"M1",tests,dates,sequence);
    assert(isequal(first.test_id,second.test_id) && isequal(first.target_index,second.target_index));
    assert(isequal(first.batch,second.batch) && isequal(first.H_N,second.H_N));
    [y,a] = utilisation(first,criterion,limit);
    [observed,b] = utilisation(second,criterion,limit);
    assert(isequal(y,observed));
    eligible = isfinite(a) & isfinite(b);
    assert(all(isfinite(a)) && isequal(~eligible,first.test_id=="M2"));
    groupNames = ["all",tests,"C"+string(1:4)];
    for k = 1:numel(groupNames)
        g = groupNames(k);
        if k == 1
            keep = true(height(first),1);
            kind = "none";
        elseif k <= 7
            keep = first.test_id~=g;
            kind = "configuration";
        else
            keep = first.batch~=dates(k-7);
            kind = "date";
        end
        use = eligible & keep;
        s = outcomes(y(use),a(use),b(use),1);
        summary(k,1) = struct('criterion',criterion,'omit_type',kind,'omit_id',g,...
            'planned',sum(keep),'paired',sum(use),'M0_abstain',sum(keep & ~isfinite(a)),...
            'M1_abstain',sum(keep & ~isfinite(b)),'observed_pass_paired',s.obs,...
            'M0_FA',s.fa0,'M1_FA',s.fa1,'FA_corrected',s.fc,'FA_new',s.fn,...
            'FA_persistent',s.fp,'FA_reduction',s.fa0-s.fa1,...
            'M0_FR',s.fr0,'M1_FR',s.fr1,'FR_corrected',s.rc,'FR_new',s.rn,...
            'FR_persistent',s.rp,'FR_increase',s.fr1-s.fr0);
    end
    summaries{j} = struct2table(summary);
    if j == 1
        targets = first(:,{'test_id','batch','target_index','H_N'});
        [~,category] = ismember(first.batch,dates);
        targets.date_group = "C"+string(category);
        targets.paired = eligible;
        targets.observed_utilisation = y;
        targets.M0_utilisation = a;
        targets.M1_utilisation = b;
        targets.observed_pass = y<1;
        targets.M0_outcome = labels(y,a);
        targets.M1_outcome = labels(y,b);
        targets.M1_status = second.source_status;
        targets.FA_change = changes(targets.M0_outcome,targets.M1_outcome,"FA",eligible);
        targets.FR_change = changes(targets.M0_outcome,targets.M1_outcome,"FR",eligible);
        [ranges,profile,boundary] = commonScales([y(eligible),a(eligible),b(eligible)],targets(eligible,:));
    end
end
result = vertcat(summaries{:});
out = fullfile(base,'Results');
if ~isfolder(out), mkdir(out); end
publish(out,'Joint_targets.csv',targets);
publish(out,'Paired_contrasts.csv',result);
publish(out,'Joint_scale_intervals.csv',ranges);
publish(out,'Joint_scale_profile.csv',profile);
publish(out,'Joint_boundaries.csv',boundary);

end

function z = pairedRows(data,criterion,model,tests,dates,sequence)
z = data(data.model==model & data.criterion==criterion,:);
assert(height(z)==54);
[present,k] = ismember(z.test_id,tests);
assert(all(present));
z.index = k;
z = sortrows(z,{'index','target_index'});
assert(isequal(z.test_id,repelem(tests(:),9)) && isequal(z.target_index,repmat((1:9)',6,1)));
assert(isequal(z.batch,repelem(reshape(dates(sequence),[],1),9)));
end

function [y,p] = utilisation(z,criterion,limit)
o = abs([z.observed_v0_m,z.observed_section_theta_rad])./limit;
q = abs([z.predicted_v0_m,z.predicted_section_theta_rad])./limit;
assert(all(isfinite(o),'all'));
available = z.source_status=="ok" & all(isfinite(q),2);
assert(isequal(available,logical(z.prediction_available)));
if criterion=="joint"
    y = max(o,[],2);
    p = max(q,[],2);
elseif criterion=="displacement"
    y = o(:,1);
    p = q(:,1);
else
    y = o(:,2);
    p = q(:,2);
end
p(~available) = NaN;
assert(max(abs(z.observed_utilisation-y))<1e-12);
assert(max(abs(z.predicted_utilisation(available)-p(available)))<1e-12);
assert(isequal(y<1,logical(z.observed_pass)) && isequal(p<1,logical(z.predicted_pass)));
assert(isequal((p<1)&(y>=1),logical(z.false_accept)));
assert(isequal((p>=1)&(y<1),logical(z.false_reject)));
assert(isequal(~available,logical(z.abstain)));
end

function x = labels(y,p)
x = repmat("unavailable",size(y));
x(y<1 & p<1) = "true_pass";
x(y>=1 & p>=1) = "true_reject";
x(y>=1 & p<1) = "FA";
x(y<1 & p>=1) = "FR";
end

function x = changes(a,b,tag,paired)
x = repmat("neither",size(a));
x(a==tag & b~=tag) = "corrected";
x(a~=tag & b==tag) = "new";
x(a==tag & b==tag) = "persistent";
x(~paired) = "unpaired";
end

function s = outcomes(y,a,b,factor)
obs = y<factor;
pa = a<factor;
pb = b<factor;
fa = ~obs & pa;
fb = ~obs & pb;
ra = obs & ~pa;
rb = obs & ~pb;
s = struct('obs',sum(obs),'fa0',sum(fa),'fa1',sum(fb),...
    'fc',sum(fa & ~fb),'fn',sum(~fa & fb),'fp',sum(fa & fb),...
    'fr0',sum(ra),'fr1',sum(rb),'rc',sum(ra & ~rb),...
    'rn',sum(~ra & rb),'rp',sum(ra & rb));
assert(s.fa0==s.fc+s.fp && s.fa1==s.fn+s.fp);
assert(s.fr0==s.rc+s.rp && s.fr1==s.rn+s.rp);
end

function [intervals,profile,boundary] = commonScales(u,t)
assert(all(isfinite(u) & u>0,'all'));
events = unique(u(:));
lo = [0;events];
hi = [events;Inf];
baseline = u<1;
n = numel(lo);
for k = 1:n
    x = hi(k);
    if isinf(x), x = 2*lo(k); end
    inside = lo(k)+(x-lo(k))/2;
    assert(inside>lo(k) && inside<x);
    assert(isequal(u<x,u<inside));
    s = outcomes(u(:,1),u(:,2),u(:,3),x);
    blocks(k,1) = struct('lower_open',lo(k),'upper',hi(k),...
        'upper_inclusive',isfinite(hi(k)),'paired',size(u,1),...
        'observed_pass',s.obs,'M0_FA',s.fa0,'M1_FA',s.fa1,...
        'FA_reduction',s.fa0-s.fa1,'M0_FR',s.fr0,'M1_FR',s.fr1,...
        'FR_increase',s.fr1-s.fr0,'changed_labels',nnz((u<x)~=baseline));
end
profile = struct2table(blocks);
anchor = find(lo<1 & hi>=1);
assert(isscalar(anchor));
rules = ["unchanged_labels","positive_FA_reduction"];
source = ["observation","M0","M1"];
count = 0;
for i = 1:2
    if i==1, match = profile.changed_labels==0; else, match = profile.FA_reduction>0; end
    assert(match(anchor));
    left = anchor;
    right = anchor;
    while left>1 && match(left-1), left=left-1; end
    while right<n && match(right+1), right=right+1; end
    assert(left>1 && right<n && ~match(left-1) && ~match(right+1));
    endpoints = [lo(left),hi(right)];
    bands(i,1) = struct('condition',rules(i),'paired',size(u,1),...
        'lower_open',endpoints(1),'upper_closed',endpoints(2),...
        'min_FA_reduction',min(profile.FA_reduction(left:right)),...
        'max_FA_reduction',max(profile.FA_reduction(left:right)),...
        'min_FR_increase',min(profile.FR_increase(left:right)),...
        'max_FR_increase',max(profile.FR_increase(left:right)));
    for side=1:2
        edge = endpoints(side);
        [row,col] = find(u==edge);
        assert(~isempty(row));
        offset = ["below","equal","above"];
        edgeName = ["lower","upper"];
        for j=1:3
            x = edge+(j-2)*eps(edge);
            s = outcomes(u(:,1),u(:,2),u(:,3),x);
            changed = nnz((u<x)~=baseline);
            if i==1, ok=changed==0; else, ok=s.fa0>s.fa1; end
            assert(ok==((side==1 && j==3)||(side==2 && j<=2)));
            for p=1:numel(row)
                count = count+1;
                checks(count,1) = struct('condition',rules(i),'endpoint',edgeName(side),...
                    'test_id',t.test_id(row(p)),'target_index',t.target_index(row(p)),...
                    'source',source(col(p)),'edge_scale',edge,'position',offset(j),...
                    'evaluated_scale',x,'changed_labels',changed,...
                    'M0_FA',s.fa0,'M1_FA',s.fa1,'FA_reduction',s.fa0-s.fa1,...
                    'M0_FR',s.fr0,'M1_FR',s.fr1,'FR_increase',s.fr1-s.fr0,...
                    'condition_met',ok);
            end
        end
    end
end
intervals = struct2table(bands);
boundary = struct2table(checks);
end

function publish(out,name,t)
path = fullfile(out,name);
[fid,msg] = fopen(path,'w','n','UTF-8');
assert(fid>=0,'%s',msg);
cleanup = onCleanup(@()fclose(fid));
fprintf(fid,'%s\n',strjoin(t.Properties.VariableNames,','));
for i=1:height(t)
    values = strings(1,width(t));
    for k=1:width(t)
        x = t{i,k};
        if isstring(x)
            assert(~contains(x,[",",newline,char(13)]));
            values(k) = x;
        else
            values(k) = sprintf('%.17g',double(x));
        end
    end
    fprintf(fid,'%s\n',char(strjoin(values,',')));
end
end
