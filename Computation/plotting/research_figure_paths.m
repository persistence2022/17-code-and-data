function [folder,data,root,row]=research_figure_paths(id)
base=fileparts(fileparts(mfilename('fullpath')));
T=readtable(fullfile(base,'Figure_Register.csv'),'TextType','string');
row=T(T.figure_id==string(id),:);assert(height(row)==1,'figures:Identifier','Unknown or duplicate figure identifier');
root=base;
if isappdata(groot,'ResearchFigureOutput'),root=getappdata(groot,'ResearchFigureOutput');end
folder=char(fileparts(fullfile(root,row.native_source)));data=char(fullfile(root,row.data_folder));
if ~isfolder(folder),mkdir(folder);end
if ~isfolder(data),mkdir(data);end
end
