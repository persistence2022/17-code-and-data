function plot_calibration_sensitivity(stageRoot)
if nargin<1,stageRoot=fileparts(fileparts(mfilename('fullpath')));end
addpath(fullfile(stageRoot,'code'));
src=fullfile(stageRoot,'results','external','laser');
search=readtable(fullfile(stageRoot,'results','external','calibration','calibration_search_full_precision.csv'));
sens=readtable(fullfile(stageRoot,'sensitivity','external','laser','development_sensitivity.csv'),'TextType','string');
pred=readtable(fullfile(src,'external_predictions.csv'),'TextType','string');
fit=jsondecode(fileread(fullfile(src,'frozen_calibration.json')));
P=sortrows(pred(pred.test_id=="T7",:),'H_N');assert(height(P)==9);
checks=["mesh80","nu035","kappa060"];rel=zeros(9,3);absolute=rel;
for k=1:3
 s=sortrows(sens(sens.check==checks(k),:),'H_N');assert(height(s)==9&&isequal(s.H_N,P.H_N));
 assert(all(s.status=="ok"));assert(isequal(s.baseline_u_m,P.predicted_laser1_m));
 rel(:,k)=s.relative_difference;absolute(:,k)=abs(s.check_u_m-s.baseline_u_m);
end
residual=abs(P.predicted_laser1_m-P.observed_laser1_m);largest=max(absolute,[],2);
comparison=table(P.H_N,P.observed_laser1_m,P.predicted_laser1_m,residual,rel(:,1),rel(:,2),rel(:,3),absolute(:,1),absolute(:,2),absolute(:,3),largest,...
 'VariableNames',{'H_N','observed_laser1_m','baseline_laser1_m','absolute_observation_residual_m','mesh_relative_change','nu_relative_change','kappa_relative_change','mesh_absolute_change_m','nu_absolute_change_m','kappa_absolute_change_m','max_tested_absolute_change_m'});
assert(height(search)==25&&search.successful_points(1)==9);
grid=false(height(search),1);grid(1:17)=true;refine=~grid;
near=search.Gref_Pa>=.75*fit.Gref_Pa&search.Gref_Pa<=1.30*fit.Gref_Pa;
scaled=sqrt(fit.objective);[best,bestidx]=min(search.scaled_RMSE);
assert(isequal(search.Gref_Pa(bestidx),fit.Gref_Pa)&&isequal(best,scaled));
visual=figure_style();searchColors=visual.searchColors;comparisonColors=visual.qualitative([4 2],:);
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 18 15.5],'Renderer','painters');
t=tiledlayout(f,2,2,'TileSpacing','loose','Padding','loose');

ax=nexttile(t);hold(ax,'on');
scatter(ax,search.Gref_Pa(grid)/1e6,100*search.scaled_RMSE(grid),25,searchColors(1,:),'o','DisplayName','Grid');
scatter(ax,search.Gref_Pa(refine)/1e6,100*search.scaled_RMSE(refine),24,searchColors(2,:),'x','LineWidth',1.0,'DisplayName','Refinement');
scatter(ax,fit.Gref_Pa/1e6,100*scaled,40,searchColors(3,:),'d','filled','DisplayName','Frozen');
set(ax,'XScale','log','YScale','log');xlim(ax,[.8 1.3e4]);ylim(ax,[4 1e3]);xlabel(ax,'G_{ref} (MPa)');ylabel(ax,'Scaled RMSE (%)');panel(ax,'a');
legend(ax,'Location','southoutside','Orientation','horizontal','NumColumns',3,'FontName','Times New Roman','FontSize',9);

ax=nexttile(t);hold(ax,'on');
scatter(ax,search.Gref_Pa(grid&near)/1e6,100*search.scaled_RMSE(grid&near),30,searchColors(1,:),'o','DisplayName','Grid');
scatter(ax,search.Gref_Pa(refine&near)/1e6,100*search.scaled_RMSE(refine&near),30,searchColors(2,:),'x','LineWidth',1.0,'DisplayName','Refinement');
xline(ax,fit.Gref_Pa/1e6,':','Color',searchColors(3,:),'LineWidth',1.0,'HandleVisibility','off');
scatter(ax,fit.Gref_Pa/1e6,100*scaled,40,searchColors(3,:),'d','filled','DisplayName','Frozen');
xlabel(ax,'G_{ref} (MPa)');ylabel(ax,'Scaled RMSE (%)');panel(ax,'b');
legend(ax,'Location','southoutside','Orientation','horizontal','NumColumns',3,'FontName','Times New Roman','FontSize',9);

ax=nexttile(t);hold(ax,'on');colors=visual.perturbColors;marks={'o','s','^'};styles={'-','--',':'};labels={'Mesh','\nu','\kappa'};
for k=1:3,plot(ax,P.H_N/1e6,100*rel(:,k),'Color',colors(k,:),'LineStyle',styles{k},'Marker',marks{k},'MarkerSize',3.5,'LineWidth',1.15,'DisplayName',labels{k});end
set(ax,'YScale','log');ylim(ax,[4e-4 1]);xlabel(ax,'Horizontal force (MN)');ylabel(ax,'Relative change (%)');panel(ax,'c');
legend(ax,'Location','southoutside','Orientation','horizontal','NumColumns',3,'FontName','Times New Roman','FontSize',9);

ax=nexttile(t);hold(ax,'on');
plot(ax,P.H_N/1e6,1000*residual,'-o','Color',comparisonColors(1,:),'MarkerSize',3.5,'LineWidth',1.15,'DisplayName','Observed residual');
plot(ax,P.H_N/1e6,1000*largest,'--s','Color',comparisonColors(2,:),'MarkerSize',3.5,'LineWidth',1.15,'DisplayName','Max tested perturbation');
set(ax,'YScale','log');ylim(ax,[.02 30]);xlabel(ax,'Horizontal force (MN)');ylabel(ax,'Absolute difference (mm)');panel(ax,'d');
legend(ax,'Location','southoutside','Orientation','horizontal','NumColumns',1,'FontName','Times New Roman','FontSize',9);

id='calibration_sensitivity';[~,out]=research_figure_paths(id);if ~isfolder(out),mkdir(out);end
core_write(search,fullfile(out,'calibration_search.csv'));core_write(sens,fullfile(out,'development_sensitivity.csv'));core_write(comparison,fullfile(out,'development_comparison.csv'));
set(f,'PaperUnits','centimeters','PaperSize',[18 15.5],'PaperPosition',[0 0 18 15.5],'PaperPositionMode','manual');
annotation(f,'rectangle',[0 0 1 1],'Color','white','LineWidth',.01);
finish_figure_style(f);export_research_figure(f,id,{},{});close(f);
end
function panel(ax,letter)
set(ax,'FontName','Times New Roman','FontSize',9,'LineWidth',.75,'Box','off','TickDir','out');grid(ax,'on');ax.GridAlpha=.11;
ax.XMinorGrid='off';ax.YMinorGrid='off';
text(ax,0,1.015,['(' letter ')'],'Units','normalized','FontName','Times New Roman','FontSize',10.5,'FontWeight','bold','Clipping','off','VerticalAlignment','bottom');
end
