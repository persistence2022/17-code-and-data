function run_external_laser(mode,analysisFolder)
if nargin<1,mode='evaluate';end
if nargin<2,analysisFolder='laser';end
here=fileparts(mfilename('fullpath'));stage=fileparts(fileparts(here));addpath(here,fullfile(stage,'code','model','pisa_model'));
out=fullfile(stage,'results','external',analysisFolder);val=fullfile(stage,'sensitivity','external',analysisFolder);
if ~isfolder(val),mkdir(val);end
rng(1202,'twister');
meta=readtable(fullfile(stage,'reference','Li_test_metadata.csv'),'TextType','string');
if strcmp(mode,'fit')
 d=readtable(fullfile(out,'development_targets.csv'),'TextType','string');assert(all(d.test_id=="T7"));m=meta(meta.test_id=="T7",:);H=d.H_N;Y=d.laser1_m;scale=max(abs(Y));
 history=[];cache=containers.Map;grid=linspace(6,10,17);loss=zeros(size(grid));
 for k=1:numel(grid),loss(k)=objective(grid(k));end
 [~,i]=min(loss);assert(isfinite(loss(i)));
 if i==1||i==numel(grid),opt=grid(i);else,opt=fminbnd(@objective,grid(i-1),grid(i+1),optimset('TolX',.002,'MaxFunEvals',35,'Display','off'));end
 score=objective(opt);fit=struct('Gref_Pa',10^opt,'objective',score,'fit_test','T7','measurement','laser1 at z=-4m','parameter_count',1,...
 'matlab_version',version,'search_boundary',i==1||i==numel(grid));
 fid=fopen(fullfile(out,'frozen_calibration.json'),'w');fprintf(fid,'%s',jsonencode(fit,PrettyPrint=true));fclose(fid);
 calibration=fullfile(stage,'results','external','calibration');if ~isfolder(calibration),mkdir(calibration);end
 core_write(array2table(history,'VariableNames',{'log10_Gref_Pa','Gref_Pa','objective','scaled_RMSE','successful_points'}),fullfile(calibration,'calibration_search_full_precision.csv'));
elseif strcmp(mode,'evaluate')
 fit=jsondecode(fileread(fullfile(out,'frozen_calibration.json')));data=readtable(fullfile(out,'evaluation_targets.csv'),'TextType','string');
 sensor=readtable(fullfile(stage,'sensitivity','reference','Li_sensor_geometry.csv'),'TextType','string');
 tests=unique(data.test_id,'stable');allR=table;allS=table;allSensors=table;profiles=struct;
 for k=1:numel(tests)
  id=tests(k);d=data(data.test_id==id,:);m=meta(meta.test_id==id,:);P=external_predict(m,d.H_N,fit.Gref_Pa);pred=external_laser_value(P,d.H_N,m,4);
  R=d;R.observed_laser1_m=d.laser1_m;R.predicted_laser1_m=pred;R.predicted_v0_m=P.v0;R.predicted_theta0_rad=P.theta0;R.status=P.status;
  R.signed_error_m=pred-d.laser1_m;R.absolute_error_m=abs(R.signed_error_m);R.relative_residual=P.relative_residual;
  R.L_D=repmat(m.L_D,height(R),1);R.h_D=repmat(m.h_D,height(R),1);R.geometry_in_pisa_domain=repmat(m.L_D>=2&&m.L_D<=6&&m.h_D>=5&&m.h_D<=15,height(R),1);
  R.response_in_pisa_domain=P.status=="ok"&abs(P.v0)/m.D_m<=.1;
  ok=P.status=="ok";e=R.signed_error_m(ok);if any(ok),rmse=sqrt(mean(e.^2));mae=mean(abs(e));bias=mean(e);emax=max(abs(e));scaled=rmse/max(abs(d.laser1_m(ok)));else,rmse=NaN;mae=NaN;bias=NaN;emax=NaN;scaled=NaN;end
  S=table(id,d.role(1),height(d),sum(ok),m.L_D,m.h_D,rmse,mae,bias,emax,scaled,all(ok),R.geometry_in_pisa_domain(1),'VariableNames',{'test_id','role','planned_points','valid_points','L_D','h_D','RMSE_m','MAE_m','bias_m','max_error_m','scaled_RMSE','complete','geometry_in_pisa_domain'});
  allR=[allR;R];allS=[allS;S];profiles.(char(id))=P.profiles;
  raw=readtable(fullfile(stage,'reference','Li2022_SI',char(id+"_observations.csv")));sensors=sensor(sensor.test_id==id,:);
  for j=1:height(sensors)
   sn=sensors(j,:);label=sn.source_label;token=regexp(label,'Laser #(\d+)','tokens','once');
   if isempty(token),field='piston_m';sensorid="actuator";else,field=['laser_' char(token{1}) '_m'];sensorid="laser"+string(token{1});end
   [tf,lo]=ismember(d.source_row_low,raw.source_row);[tf2,hi]=ismember(d.source_row_high,raw.source_row);assert(all(tf&tf2));
   w=d.interpolation_weight;obs=(1-w).*raw.(field)(lo)+w.*raw.(field)(hi);uv=external_laser_value(P,d.H_N,m,sn.above_ground_a_m);
   usable=~strcmpi(string(sn.all_zero),"True");
   SR=table(repmat(id,height(d),1),d.role,repmat(sensorid,height(d),1),repmat(sn.above_ground_a_m,height(d),1),d.H_N,obs,uv,uv-obs,repmat(usable,height(d),1),P.status,...
    'VariableNames',{'test_id','role','sensor_id','height_above_ground_m','H_N','observed_displacement_m','predicted_displacement_m','signed_error_m','source_channel_usable','model_status'});
   allSensors=[allSensors;SR];
  end
 end
 d=data(data.test_id=="T7",:);m=meta(meta.test_id=="T7",:);base=external_predict(m,d.H_N,fit.Gref_Pa);ub=external_laser_value(base,d.H_N,m,4);A=table;
 settings=[80 .30 .50;40 .35 .50;40 .30 .60];labels=["mesh80";"nu035";"kappa060"];
 for k=1:3
  p=external_predict(m,d.H_N,fit.Gref_Pa,settings(k,1),settings(k,2),settings(k,3));u=external_laser_value(p,d.H_N,m,4,settings(k,2),settings(k,3));
  rr=table(repmat(labels(k),height(d),1),d.H_N,ub,u,abs(u-ub)./max(abs(u),1e-10),p.status,'VariableNames',{'check','H_N','baseline_u_m','check_u_m','relative_difference','status'});A=[A;rr];
 end
core_write(table2struct(allR),fullfile(out,'external_predictions.csv'));
core_write(table2struct(allS),fullfile(out,'external_test_summary.csv'));
core_write(table2struct(allSensors),fullfile(out,'sensor_predictions.csv'));
core_write(table2struct(A),fullfile(val,'development_sensitivity.csv'));

else,error('Use fit or evaluate');end
 function loss=objective(x)
  key=sprintf('%.14g',x);if isKey(cache,key),loss=cache(key);return,end
  p=external_predict(m,H,10^x);pred=external_laser_value(p,H,m,4);ok=p.status=="ok";
  if all(ok),score=sqrt(mean(((pred-Y)/scale).^2));loss=score^2;else,score=NaN;loss=Inf;end
  history(end+1,:)=[x 10^x loss score sum(ok)];cache(key)=loss;
 end
end
