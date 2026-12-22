function draw_figures(destination)
base=fileparts(mfilename('fullpath'));
if nargin<1,destination=fullfile(base,'Figures');end
if ~isfolder(destination),mkdir(destination);end
previous=path;
restore=onCleanup(@()path(previous));
addpath(fullfile(base,'code'),fullfile(base,'plotting'),fullfile(base,'h3','code'),fullfile(fileparts(base),'Additional_Analyses'));
setappdata(groot,'ResearchFigureOutput',destination);
cleanup=onCleanup(@()rmappdata(groot,'ResearchFigureOutput'));
dir5=fullfile(destination,'figures','main','sand_coupling');
if ~isfolder(dir5),mkdir(dir5);end
Figure_05(fileparts(base),dir5);
dirS24=fullfile(destination,'figures','supplementary','rank_transition');
if ~isfolder(dirS24),mkdir(dirS24);end
Figure_S24(fileparts(base),dirS24);
dirS25=fullfile(destination,'figures','supplementary','load_brackets');
if ~isfolder(dirS25),mkdir(dirS25);end
Figure_S25(fileparts(base),dirS25);
plot_core(base);
plot_mechanism_extensions(base);
plot_external_evidence(base);
plot_calibration_sensitivity(base);
plot_four_channel_mechanism(base);
plot_midas_transfer(base);
plot_h3;
plot_h3_physical;
end
