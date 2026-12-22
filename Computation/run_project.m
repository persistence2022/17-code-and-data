function run_project(mode)
if nargin<1,mode='example';end
base=fileparts(mfilename('fullpath'));
previous=path;
restore=onCleanup(@()path(previous));
addpath(genpath(fullfile(base,'code')),fullfile(base,'h3','code'),fullfile(base,'Coupling'));
addpath(fullfile(base,'Reaction_Shares'),fullfile(base,'Screening_Contrasts'),fullfile(base,'Order_Sensitivity'));
addpath(fullfile(base,'Observation_Error_Decomposition'),genpath(fullfile(base,'sensitivity','midas')));
switch string(mode)
 case "example"
  run_core('example');
 case "model"
  run_core('formal');
  extract_mechanism_profiles(base);
  extract_reaction_branches(base);
  run_channel_factorial('formal');
  run_shared;
 case "physical"
  run_external_laser('fit');
  run_external_laser('evaluate');
  run_midas_transfer('fit');
  run_midas_transfer('evaluate');
  run_midas_transfer('sensitivity');
  run_independent_continuation;
 case "screening"
  run_h3('formal');
  run_h3('mesh80');
  run_h3('mesh80_tol1e8');
  plan_h3_queries;
 case "mesh"
  run_order_mesh;
  check_peak_resolution("refine");
 case "summaries"
  evaluate_h3;
  capacity_h3;
  physical_screening_h3;
  run_observation_sensitivity;
  run_observation_error_decomposition;
  run_reaction_shares;
  run_screening_contrasts;
  run_decision_loss;
  run_order_sensitivity(true);
  run_peak_recovery;
  run_rank_stability;
  check_peak_resolution("read_mesh");
 otherwise
  error('Select example, model, physical, screening, mesh or summaries.');
end
end
