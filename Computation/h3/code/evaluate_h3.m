function evaluate_h3()

root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results','formal');
F=readtable(fullfile(out,'features.csv'),TextType='string');R=readtable(fullfile(out,'reference.csv'),TextType='string');
P=readtable(fullfile(out,'query_rankings.csv'),TextType='string');T=readtable(fullfile(out,'ranking_cost.csv'),TextType='string');
assert(isequal(F.id,R.id));n=height(F);u=abs([R.v_ref_m R.theta_ref_rad])./[.2 deg2rad(.5)];
truth=max(u,[],2)<1;refok=all(isfinite(u),2)&R.relative_residual<1e-9;
approx=abs([F.v_two_m F.theta_two_rad])./[.2 deg2rad(.5)];pred=max(approx,[],2)<1;known=all(isfinite(approx),2);
querycost=R.warm_s;hasfrozen=isfinite(F.v_frozen_m);
fallback=~logical(R.warm_converged)&hasfrozen;querycost(fallback)=querycost(fallback)+R.target_from_zero_s(fallback);
querycost(~hasfrozen)=R.target_from_zero_s(~hasfrozen);
budget=[0 1 2 4 8 16 24 48];rows=struct([]);caseRows=struct([]);baseRows=struct([]);
for g=1:4
 ix=find(F.geometry_id==g);fullcost=sum(F.frozen_s(ix)+querycost(ix));common=sum(F.frozen_s(ix)+F.two_step_s(ix));
 for j=1:height(T)
  if T.geometry_id(j)~=g,continue,end
  ranking=P(P.geometry_id==g&P.policy==T.policy(j)&P.seed==T.seed(j),:);assert(height(ranking)==48);
  [present,ordered]=ismember(ranking.id,F.id);assert(all(present));
  for b=budget
   queried=false(n,1);queried(ordered(1:b))=true;
   d=pred;k=known;d(queried)=truth(queried);k(queried)=refok(queried);
   valid=refok(ix)&k(ix);fa=sum(d(ix)&~truth(ix)&valid);fr=sum(~d(ix)&truth(ix)&valid);
   un=sum(~k(ix));cost=common+T.ranking_s(j)+sum(querycost(queried));
   rows=[rows;struct('geometry_id',g,'policy',T.policy(j),'seed',T.seed(j),'budget',b,'planned',48,'reference_available',sum(refok(ix)),'reference_unavailable',sum(~refok(ix)),...
    'prediction_unavailable',un,'joint_evaluable',sum(valid),'false_accept',fa,'false_reject',fr,'disagreement',fa+fr,'query_count',b,'query_saving_fraction',1-b/48,'total_s',cost,'solve_all_s',fullcost,'time_saving_fraction',1-cost/fullcost)];
  end
 end
 for method=["M0" "FRC1" "FRC2" "full"]
  switch method
   case "M0",q=[F.v_frozen_m F.theta_frozen_rad];cost=sum(F.frozen_s(ix));
   case "FRC1",q=[F.v_one_m F.theta_one_rad];cost=NaN;
   case "FRC2",q=[F.v_two_m F.theta_two_rad];cost=common;
   case "full",q=[R.v_ref_m R.theta_ref_rad];cost=fullcost;
  end
  ku=all(isfinite(q),2);uu=abs(q)./[.2 deg2rad(.5)];d=max(uu,[],2)<1;valid=refok(ix)&ku(ix);
  baseRows=[baseRows;struct('geometry_id',g,'method',method,'planned',48,'reference_available',sum(refok(ix)),'prediction_unavailable',sum(~ku(ix)),...
    'joint_evaluable',sum(valid),'false_accept',sum(d(ix)&~truth(ix)&valid),'false_reject',sum(~d(ix)&truth(ix)&valid),'total_s',cost)];
 end
 for j=ix'
  caseRows=[caseRows;struct('id',F.id(j),'geometry_id',g,'reference_available',refok(j),'reference_pass',truth(j)&&refok(j),'frc2_available',known(j),'frc2_pass',pred(j)&&known(j),'u_reference',max(u(j,:)),'u_frc2',max(approx(j,:)),'query_s',querycost(j),'response_range',R.response_range(j))];
 end
end
writetable(struct2table(rows),fullfile(out,'decision_metrics.csv'));
writetable(struct2table(baseRows),fullfile(out,'baseline_metrics.csv'));
writetable(struct2table(caseRows),fullfile(out,'case_decisions.csv'));
M=struct2table(rows);assert(all(M.query_count==M.budget));
assert(all(M.disagreement(M.budget==48)==0));assert(all(M.joint_evaluable(M.budget==48)==M.reference_available(M.budget==48)));

end
