function export_research_figure(f,id,arrays,names)
[folder,data]=research_figure_paths(id);
assert(numel(arrays)==numel(names),'figures:DataNames','Figure arrays and names must correspond');
for k=1:numel(arrays)
 T=arrays{k};
 if istable(T)
  for j=1:width(T),n=T.Properties.VariableNames{j};if isstring(T.(n)),T.(n)=fillmissing(T.(n),'constant',"");end,end
 end
 core_write(T,char(fullfile(data,string(names{k})+'.csv')));
end
if ~isempty(arrays),save(fullfile(data,'figure_data.mat'),'arrays','names');end
normalise_figure_fonts(f);
panel_polish(f,id);
drawnow;ax=findall(f,'Type','axes');
props={'XLim','YLim','ZLim','XTick','YTick','ZTick'};
for k=1:numel(ax)
 for j=1:numel(props),ax(k).([props{j} 'Mode'])='manual';end
end
set(f,'Units','centimeters');canvasSize=f.Position(3:4);margin=.14;
layouts=findall(f,'Type','tiledlayout');
for k=1:numel(layouts)
 layouts(k).Units='normalized';
 layouts(k).OuterPosition=[margin./canvasSize 1-2*margin./canvasSize];
end
set(f,'PaperUnits','centimeters','PaperSize',canvasSize, ...
 'PaperPosition',[0 0 canvasSize],'PaperPositionMode','manual');
drawnow;
if string(id)=="equilibrium_balance",moment_detail(f);end
drawnow;
style_quantitative(f,id);
savefig(f,fullfile(folder,string(id)+'.fig'));
export_vector_pdf(f,fullfile(folder,string(id)+'.pdf'));
if ispc
 print(f,fullfile(folder,string(id)+'.emf'),'-dmeta','-painters');
end
print(f,fullfile(folder,string(id)+'.svg'),'-dsvg','-painters');
end
