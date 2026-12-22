function physical_screening_h3()
root=fileparts(fileparts(mfilename('fullpath')));closure=fileparts(root);out=fullfile(root,'results','physical');if ~isfolder(out),mkdir(out);end
T=readtable(fullfile(closure,'results','midas','predictions.csv'),TextType='string');meta=readtable(fullfile(closure,'reference','midas_transfer','metadata.csv'),TextType='string');
T=T(T.variant=="primary"&T.role=="geometry_evaluation",:);assert(height(T)==108);
tests=["M1" "M2" "M3" "M7" "M9" "M10"];assert(isequal(sort(unique(T.test_id)),sort(tests')));
rows=struct([]);
for k=1:height(T)
 m=meta(meta.test_id==T.test_id(k),:);assert(height(m)==1);
 area=pi*(m.D_m^2-(m.D_m-2*m.t_m)^2)/4;GA=m.E_Pa/(2*(1+.30))*area*.50;
 obsTheta=-deg2rad(T.observed_theta_deg(k))+T.H_N(k)/GA;
 obs=[abs(T.observed_v0_m(k))/.2 abs(obsTheta)/deg2rad(.5)];
 pr=[abs(T.predicted_v0_m(k))/.2 abs(T.predicted_section_theta_rad(k))/deg2rad(.5)];
 for criterion=["displacement" "rotation" "joint"]
  if criterion=="displacement",u=obs(1);v=pr(1);elseif criterion=="rotation",u=obs(2);v=pr(2);else,u=max(obs);v=max(pr);end
  available=T.status(k)=="ok"&&isfinite(v);observedPass=u<1;predictedPass=available&&v<1;
  rows=[rows;struct('test_id',T.test_id(k),'batch',T.batch(k),'target_index',T.target_index(k),'model',T.model(k),'criterion',criterion,'H_N',T.H_N(k),'GA_N',GA,'observed_v0_m',T.observed_v0_m(k),'observed_section_theta_rad',obsTheta,'predicted_v0_m',T.predicted_v0_m(k),'predicted_section_theta_rad',T.predicted_section_theta_rad(k),'observed_utilisation',u,'predicted_utilisation',v,'observed_signed_margin',1-u,'predicted_signed_margin',1-v,'observed_pass',observedPass,'predicted_pass',predictedPass,'prediction_available',available,'false_accept',available&&predictedPass&&~observedPass,'false_reject',available&&~predictedPass&&observedPass,'abstain',~available,'source_status',T.status(k))];
 end
end
Q=struct2table(rows);writetable(Q,fullfile(out,'physical_decisions.csv'));
S=struct([]);
for level=["test" "date_cluster" "all"]
 if level=="test",groups=tests;elseif level=="date_cluster",groups=unique(Q.batch)';else,groups="all";end
 for group=groups
  for model=["M0" "M1"]
   for criterion=["displacement" "rotation" "joint"]
    ix=Q.model==model&Q.criterion==criterion;if level=="test",ix=ix&Q.test_id==group;elseif level=="date_cluster",ix=ix&Q.batch==group;end
    Z=Q(ix,:);assert(~isempty(Z));S=[S;struct('level',level,'group',group,'model',model,'criterion',criterion,'planned',height(Z),'observed_pass',sum(Z.observed_pass),'observed_reject',sum(~Z.observed_pass),'evaluable',sum(Z.prediction_available),'false_accept',sum(Z.false_accept),'false_reject',sum(Z.false_reject),'abstain',sum(Z.abstain),'nearest_observed_boundary_distance',min(abs(Z.observed_signed_margin)))];
   end
  end
 end
end
writetable(struct2table(S),fullfile(out,'physical_decision_summary.csv'));
paired=struct([]);
for criterion=["displacement" "rotation" "joint"]
 A=Q(Q.model=="M0"&Q.criterion==criterion,:);B=Q(Q.model=="M1"&Q.criterion==criterion,:);
 A=sortrows(A,{'test_id','target_index'});B=sortrows(B,{'test_id','target_index'});assert(isequal(A.test_id,B.test_id)&&isequal(A.target_index,B.target_index));
 ix=A.prediction_available&B.prediction_available;
 for model=["M0" "M1"]
  if model=="M0",Z=A(ix,:);else,Z=B(ix,:);end
  paired=[paired;struct('criterion',criterion,'model',model,'paired_count',height(Z),'false_accept',sum(Z.false_accept),'false_reject',sum(Z.false_reject),'observed_pass',sum(Z.observed_pass),'observed_reject',sum(~Z.observed_pass))];
 end
end
writetable(struct2table(paired),fullfile(out,'physical_paired_metrics.csv'));

end
