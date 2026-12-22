function plan_h3_queries()

root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results','formal');
F=readtable(fullfile(out,'features.csv'),TextType='string');
rows=struct([]);times=struct([]);
for g=1:4
 ix=find(F.geometry_id==g);assert(numel(ix)==48);
 for p=1:22
  started=tic;
  if p==1
   policy="correction_risk";seed=0;
   q2=[F.v_two_m(ix) F.theta_two_rad(ix)];q1=[F.v_one_m(ix) F.theta_one_rad(ix)];
   u2=abs(q2)./[.2 deg2rad(.5)];difference=abs(q2-q1)./[.2 deg2rad(.5)];
   priority=max(difference./max(abs(u2-1),1e-12),[],2);priority(any(~isfinite(q1)|~isfinite(q2),2))=Inf;
  elseif p==2
   policy="margin";seed=0;u2=abs([F.v_two_m(ix) F.theta_two_rad(ix)])./[.2 deg2rad(.5)];priority=-min(abs(u2-1),[],2);priority(any(~isfinite(u2),2))=Inf;
  else
   policy="random";seed=1199+p;s=RandStream('mt19937ar','Seed',seed);priority=rand(s,numel(ix),1);
  end
  [~,order]=sortrows(table(-priority,F.id(ix)),[1 2]);elapsed=toc(started);
  for k=1:numel(ix)
   j=ix(order(k));rows=[rows;struct('geometry_id',g,'policy',policy,'seed',seed,'rank',k,'id',F.id(j),'score',priority(order(k)))];
  end
  times=[times;struct('geometry_id',g,'policy',policy,'seed',seed,'ranking_s',elapsed)];
 end
end
writetable(struct2table(rows),fullfile(out,'query_rankings.csv'));
writetable(struct2table(times),fullfile(out,'ranking_cost.csv'));

end
