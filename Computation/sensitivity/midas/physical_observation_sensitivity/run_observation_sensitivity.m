function run_observation_sensitivity()
out=fileparts(mfilename('fullpath'));
root=fullfile(out,'..','..','..');
predictionFile=fullfile(root,'results','midas','predictions.csv');
metadataFile=fullfile(root,'reference','midas_transfer','metadata.csv');
mainDecisionFile=fullfile(root,'h3','results','physical','physical_decisions.csv');
P=readtable(predictionFile,TextType='string');
P=P(P.variant=="primary" & P.role=="geometry_evaluation",:);
M=readtable(metadataFile,TextType='string');
assert(height(P)==108 && numel(unique(P.test_id))==6 && numel(unique(P.batch))==4);
[found,ix]=ismember(P.test_id,M.test_id);assert(all(found));
A=pi*(M.D_m(ix).^2-(M.D_m(ix)-2*M.t_m(ix)).^2)/4;
E=M.E_Pa(ix);H=P.H_N;
thetaBase=-deg2rad(P.observed_theta_deg)+H./(.50*E./(2*(1+.30)).*A);
Ubase=max([abs(P.observed_v0_m)/.2,abs(thetaBase)/deg2rad(.5)],[],2);
predU=max([abs(P.predicted_v0_m)/.2,abs(P.predicted_section_theta_rad)/deg2rad(.5)],[],2);
available=P.status=="ok" & isfinite(P.predicted_v0_m) & isfinite(P.predicted_section_theta_rad);
keys=P.test_id+"_"+string(P.target_index);
commonKeys=intersect(keys(P.model=="M0" & available),keys(P.model=="M1" & available));
isCommon=ismember(keys,commonKeys);assert(numel(commonKeys)==45);
Q=readtable(mainDecisionFile,TextType='string');Q=Q(Q.criterion=="joint",:);
qkeys=Q.test_id+"_"+string(Q.target_index)+"_"+Q.model;
[found,qix]=ismember(keys+"_"+P.model,qkeys);assert(all(found));
assert(max(abs(Q.observed_section_theta_rad(qix)-thetaBase))<1e-13);
assert(all(Q.observed_pass(qix)==(Ubase<1)));
assert(all(Q.prediction_available(qix)==available));
parameterPairs=[.30 .50;.30 .60;.35 .50;.35 .60];
allDecisions=table;summary=table;
for c=1:4
 nu=parameterPairs(c,1);kappa=parameterPairs(c,2);
 label=string(sprintf('nu_%.2f_kappa_%.2f',nu,kappa));
 ga=kappa*E./(2*(1+nu)).*A;
 theta=-deg2rad(P.observed_theta_deg)+H./ga;
 obsU=max([abs(P.observed_v0_m)/.2,abs(theta)/deg2rad(.5)],[],2);
 observedPass=obsU<1;predictedPass=available & predU<1;
 fa=available & predictedPass & ~observedPass;
 fr=available & ~predictedPass & observedPass;
 baseFA=available & predU<1 & Ubase>=1;
 baseFR=available & predU>=1 & Ubase<1;
 n=height(P);
 T=table(repmat(label,n,1),repmat(nu,n,1),repmat(kappa,n,1),P.test_id,P.batch,P.target_index,P.model,H,ga,P.observed_theta_deg,P.observed_v0_m,theta,thetaBase,theta-thetaBase,obsU,Ubase,observedPass,Ubase<1,observedPass~=(Ubase<1),P.predicted_v0_m,P.predicted_section_theta_rad,predU,predictedPass,available,fa,fr,~available,fa~=baseFA|fr~=baseFR,isCommon,...
  VariableNames={'configuration','nu','kappa','test_id','batch','target_index','model','H_N','GA_N','source_theta_deg','observed_v0_m','observed_section_theta_rad','baseline_observed_section_theta_rad','theta_change_rad','observed_utilisation','baseline_observed_utilisation','observed_pass','baseline_observed_pass','observed_class_changed','frozen_predicted_v0_m','frozen_predicted_section_theta_rad','frozen_predicted_utilisation','predicted_pass','prediction_available','false_accept','false_reject','abstain','error_class_changed','common_available_target'});
 allDecisions=[allDecisions;T];
 for scope=["all_planned","common_available"]
  if scope=="all_planned",S=T;else,S=T(T.common_available_target,:);end
  for model=["M0","M1"]
   Smodel=S(S.model==model,:);
   summary=[summary; metric(Smodel,label,nu,kappa,scope,"all","all",model)];
   for id=unique(Smodel.test_id)'
    summary=[summary;metric(Smodel(Smodel.test_id==id,:),label,nu,kappa,scope,"test",id,model)];
   end
   for batch=unique(Smodel.batch)'
    summary=[summary;metric(Smodel(Smodel.batch==batch,:),label,nu,kappa,scope,"date",batch,model)];
   end
  end
 end
end
observations=allDecisions(allDecisions.model=="M0",:);
changedTargets=observations(observations.observed_class_changed,:);
changedErrors=allDecisions(allDecisions.error_class_changed,:);
writetable(allDecisions,fullfile(out,'all_decisions.csv'));
writetable(summary,fullfile(out,'decision_summary.csv'));
writetable(summary(summary.level=="all",:),fullfile(out,'aggregate_summary.csv'));
writetable(observations,fullfile(out,'observation_mapping_combinations.csv'));
writetable(changedTargets,fullfile(out,'changed_observed_targets.csv'));
writetable(changedErrors,fullfile(out,'changed_error_targets.csv'));
end
function T=metric(S,label,nu,kappa,scope,level,group,model)
T=table(label,nu,kappa,scope,level,group,model,height(S),sum(S.prediction_available),sum(S.observed_pass),sum(~S.observed_pass),sum(S.false_accept),sum(S.false_reject),sum(S.abstain),sum(S.observed_class_changed),sum(S.error_class_changed),min(abs(S.observed_utilisation-1)),max(abs(S.theta_change_rad)),...
 VariableNames={'configuration','nu','kappa','scope','level','group','model','planned','evaluable','observed_pass','observed_reject','false_accept','false_reject','abstain','changed_observed_targets','changed_error_targets','nearest_joint_boundary_distance','maximum_rotation_shift_rad'});
end
