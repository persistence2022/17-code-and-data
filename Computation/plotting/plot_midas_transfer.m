function plot_midas_transfer(stage)
if nargin<1,stage=fileparts(fileparts(mfilename('fullpath')));end
addpath(fullfile(stage,'code'));
src=fullfile(stage,'results','midas');out=stage;
P=readtable(fullfile(src,'predictions.csv'),'TextType','string');
E=readtable(fullfile(src,'prediction_metrics.csv'),'TextType','string');
B=readtable(fullfile(src,'moment_predictions_oriented.csv'),'TextType','string');
G=readtable(fullfile(stage,'reference','midas_transfer','metadata.csv'),'TextType','string');
C=readtable(fullfile(src,'calibration_search.csv'),'TextType','string');
S=readtable(fullfile(src,'sensitivity_summary.csv'),'TextType','string');
visual=figure_style();cols=[visual.models.M0;visual.models.M1];obs=visual.observed;
ids=["M1","M2","M3","M7","M9","M10"];
Q=P(P.variant=="primary",:);
[f,t]=canvas(2,3,180,148);
for j=1:6
 ax=nexttile(t);hold(ax,'on');a=sortrows(Q(Q.test_id==ids(j)&Q.model=="M0",:),'target_index');
 plot(ax,a.lvdt1_m,a.H_N/1e6,'-o','Color',obs,'MarkerSize',3.5,'LineWidth',1.4,'DisplayName','Observed');
 for k=1:2
  b=sortrows(Q(Q.test_id==ids(j)&Q.model=="M"+string(k-1),:),'target_index');
  if all(b.status=="ok"),ln=plot(ax,b.predicted_lvdt1_m,b.H_N/1e6,style(k),'Color',cols(k,:),'MarkerSize',3,'LineWidth',1.4,'DisplayName',"M"+string(k-1));if k==1,ln.Marker='s';else,ln.Marker='o';ln.MarkerFaceColor=cols(k,:);end;end
 end
 if j==2,text(ax,.965,.115,'Model M1 unavailable','Units','normalized','HorizontalAlignment','right','FontSize',8,'Color',[.35 .35 .35]);end
 xlabel(ax,'LVDT 1 displacement (m)');ylabel(ax,'Lateral load (MN)');panel(ax,char('a'+j-1));
 g=G(G.test_id==ids(j),:);condition(ax,sprintf('%s   D = %g m, L = %g m',char(ids(j)),g.D_m,g.L_m));
 xlim(ax,[0 max([a.lvdt1_m;a.predicted_lvdt1_m])*1.07]);ylim(ax,[0 max(a.H_N)/1e6*1.07]);
 if j==1,lg=legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);lg.Layout.Tile='south';end
end
savefigure(f,'physical_transfer',out,{Q,G},{'predictions','geometry'});

[f,t]=canvas(2,2,180,143);outputs=["lvdt1","lvdt2","mudline_displacement","derived_rotation"];
ylabs={'LVDT 1 NRMSE (%)','LVDT 2 NRMSE (%)','Mudline displacement NRMSE (%)','Derived rotation NRMSE (%)'};
for j=1:4
 ax=nexttile(t);hold(ax,'on');v=nan(6,2);
 for i=1:6
  for k=1:2
   a=E(E.variant=="primary"&E.scope=="all_targets"&E.output==outputs(j)&E.test_id==ids(i)&E.model=="M"+string(k-1),:);
   if ~isempty(a),v(i,k)=a.normalised_RMSE_pct;end
  end
 end
 for i=1:6
  if all(isfinite(v(i,:))),plot(ax,[i-.15 i+.15],v(i,:),'-','Color',[.65 .65 .65],'HandleVisibility','off');end
 end
 scatter(ax,(1:6)-.15,v(:,1),30,cols(1,:),'s','DisplayName','M0');scatter(ax,(1:6)+.15,v(:,2),32,cols(2,:),'o','filled','DisplayName','M1');
 if j<3,yline(ax,10,':','Color',[.3 .3 .3],'HandleVisibility','off');end
 text(ax,2.18,.09*max(v,[],'all','omitnan'),'NA','Color',cols(2,:),'HorizontalAlignment','center','FontSize',8);
 xticks(ax,1:6);xticklabels(ax,ids);xlim(ax,[.5 6.5]);ylim(ax,[0 max(v,[],'all','omitnan')*1.15]);
 ylabel(ax,ylabs{j});xlabel(ax,'Geometry evaluation test');panel(ax,char('a'+j-1));
 if j==1,lg=legend(ax,'Location','southoutside','Orientation','horizontal');lg.Layout.Tile='south';end
end
savefigure(f,'transfer_error_structure',out,{E,Q},{'error_metrics','predictions'});

[f,t]=canvas(2,3,180,145);bmids=["M1","M3","M7","M9","M10","M11"];
for j=1:6
 ax=nexttile(t);hold(ax,'on');g=G(G.test_id==bmids(j),:);
 a=sortrows(B(B.variant=="primary"&B.model=="M0"&B.test_id==bmids(j)&B.target_index==9,:),'z_up_m');
 scale=a.H_N(1)*g.h_m;plot(ax,a.observed_M_Nm_oriented/scale,-a.z_up_m/g.L_m,'-o','Color',obs,'LineWidth',1.4,'MarkerSize',4,'DisplayName','Observed');
 momentRange=a.observed_M_Nm_oriented/scale;depthRange=-a.z_up_m/g.L_m;
 for k=1:2
  b=sortrows(B(B.variant=="primary"&B.model=="M"+string(k-1)&B.test_id==bmids(j)&B.target_index==9,:),'z_up_m');
  ln=plot(ax,b.predicted_M_Nm/scale,-b.z_up_m/g.L_m,style(k),'Color',cols(k,:),'LineWidth',1.4,'MarkerSize',3,'DisplayName',"M"+string(k-1));if k==1,ln.Marker='s';else,ln.Marker='o';ln.MarkerFaceColor=cols(k,:);end
  momentRange=[momentRange;b.predicted_M_Nm/scale];depthRange=[depthRange;-b.z_up_m/g.L_m];
 end
 momentLimits=[min(momentRange) max(momentRange)];depthLimits=[min([0;depthRange]) max([0;depthRange])];
 momentPad=.04*max(diff(momentLimits),eps);depthPad=.03*max(diff(depthLimits),eps);
 xlim(ax,momentLimits+[-momentPad momentPad]);ylim(ax,depthLimits+[-depthPad depthPad]);
 yline(ax,0,':','Color',[.5 .5 .5],'HandleVisibility','off');ax.YDir='reverse';
 xlabel(ax,'Bending moment / (Hh)');ylabel(ax,'Depth / L');panel(ax,char('a'+j-1));condition(ax,bmids(j));
 if j==1,lg=legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);lg.Layout.Tile='south';end
end
savefigure(f,'independent_bending',out,{B,G},{'moment_predictions_oriented','geometry'});

[f,t]=canvas(2,2,180,143);vnames=["lower_exponent","primary","higher_exponent"];exponents=[.35 .5 .65];exponentColors=visual.exponentColors;marks={'^','o','s'};ls={'--','-',':'};
ax=nexttile(t);hold(ax,'on');
for j=1:3
 a=sortrows(C(C.variant==vnames(j)&isfinite(C.loss),:),'Gref_Pa');
 plot(ax,a.Gref_Pa/1e6,a.loss,ls{j},'Color',exponentColors(j,:),'Marker',marks{j},'MarkerSize',3,'DisplayName',sprintf('Exponent %.2f',a.exponent(1)));
end
ax.XScale='log';ax.YScale='log';xlabel(ax,'Effective stiffness scale (MPa)');ylabel(ax,'Calibration loss');panel(ax,'a');legend(ax,'Location','southoutside','FontSize',8);
ax=nexttile(t);hold(ax,'on');a=sortrows(Q(Q.test_id=="M4"&Q.model=="M1",:),'target_index');
plot(ax,a.lvdt1_m(1:5),a.predicted_lvdt1_m(1:5),'o','Color',visual.lvdtColors(1,:),'MarkerFaceColor',visual.lvdtColors(1,:),'DisplayName','Fit, LVDT 1');
plot(ax,a.lvdt1_m(6:9),a.predicted_lvdt1_m(6:9),'o','Color',visual.lvdtColors(1,:),'DisplayName','High load, LVDT 1');
plot(ax,a.lvdt2_m(1:5),a.predicted_lvdt2_m(1:5),'s','Color',visual.lvdtColors(2,:),'MarkerFaceColor',visual.lvdtColors(2,:),'DisplayName','Fit, LVDT 2');
plot(ax,a.lvdt2_m(6:9),a.predicted_lvdt2_m(6:9),'s','Color',visual.lvdtColors(2,:),'DisplayName','High load, LVDT 2');
mx=max([a.lvdt1_m;a.lvdt2_m;a.predicted_lvdt1_m;a.predicted_lvdt2_m])*1.05;
plot(ax,[0 mx],[0 mx],':','Color',[.65 .65 .65],'HandleVisibility','off');parityLimits=[-.03*mx mx];xlim(ax,parityLimits);ylim(ax,parityLimits);
xlabel(ax,'Observed displacement (m)');ylabel(ax,'Predicted displacement (m)');panel(ax,'b');legend(ax,'Location','southoutside','NumColumns',2,'FontSize',8);
ax=nexttile(t);hold(ax,'on');
for j=1:3
 vals=nan(6,1);
 for i=1:6
  a=E(E.variant==vnames(j)&E.model=="M1"&E.scope=="all_targets"&ismember(E.output,["lvdt1","lvdt2"])&E.test_id==ids(i),:);
  if ~isempty(a),vals(i)=max(a.normalised_RMSE_pct);end
 end
 plot(ax,(1:6)+.13*(j-2),vals,marks{j},'Color',exponentColors(j,:),'MarkerSize',5,'LineWidth',1.1,'DisplayName',sprintf('Exponent %.2f',exponents(j)));
end
yline(ax,10,':','Color',[.5 .5 .5],'HandleVisibility','off');xticks(ax,1:6);xticklabels(ax,ids);xlim(ax,[.5 6.5]);ylim(ax,[0 23]);
xlabel(ax,'Geometry evaluation test');ylabel(ax,'Maximum two-channel NRMSE (%)');panel(ax,'c');text(ax,2,2.2,'NA','HorizontalAlignment','center','FontSize',8);
legend(ax,'Location','southoutside','FontSize',8);
ax=nexttile(t);hold(ax,'on');checks=["mesh80","nu035","kappa060"];labs={'Mesh','Poisson ratio','Shear factor'};v=zeros(3,4);outs=["lvdt1","lvdt2","v0","rotation_deg"];
for i=1:3,for j=1:4,a=S(S.check==checks(i)&S.output==outs(j),:);if isempty(a),error('Missing sensitivity %s %s',checks(i),outs(j));end;v(i,j)=a.max_relative_difference_pct;end,end
assert(all(v>0,'all'));marks={'o','s','^','d'};
for j=1:4,scatter(ax,(1:3)+.16*(j-2.5),v(:,j),30,visual.outputColors(j,:),marks{j},'filled');end
set(ax,'YScale','log');xlim(ax,[.5 3.5]);ylim(ax,[.001 3]);yticks(ax,[.001 .01 .1 1]);grid(ax,'on');
xticks(ax,1:3);xticklabels(ax,labs);xtickangle(ax,15);ylabel(ax,'Maximum response change (%)');panel(ax,'d');
legend(ax,{'LVDT 1','LVDT 2','Mudline displacement','Derived rotation'},'Location','southoutside','NumColumns',2,'FontSize',8);
savefigure(f,'transfer_sensitivity',out,{C,E,S,Q},{'calibration_search','error_metrics','sensitivity_summary','predictions'});

[f,t]=canvas(1,2,180,81);extra=["M4","M8","M11","M5","M6","M12"];
for j=1:2
 ax=nexttile(t);hold(ax,'on');v=nan(6,2);
 for i=1:6
  for k=1:2
   oo=["lvdt1","lvdt2"];if j==2,oo=["mudline_displacement","derived_rotation"];end
   a=E(E.variant=="primary"&E.model=="M1"&E.scope=="all_targets"&E.test_id==extra(i)&E.output==oo(k),:);v(i,k)=a.normalised_RMSE_pct;
  end
 end
 b=bar(ax,v);panelColors=visual.lvdtColors;if j==2,panelColors=visual.outputColors(3:4,:);end;b(1).FaceColor=panelColors(1,:);b(2).FaceColor=panelColors(2,:);
 if j==1,yline(ax,10,':','Color',[.4 .4 .4],'HandleVisibility','off');end
 xticks(ax,1:6);xticklabels(ax,extra);ylabel(ax,'NRMSE (%)');xlabel(ax,'Configuration and medium challenge');panel(ax,char('a'+j-1));
 labs={'LVDT 1','LVDT 2'};if j==2,labs={'Mudline displacement','Derived rotation'};end
 legend(ax,labs,'Location','southoutside','FontSize',8);
end
savefigure(f,'transfer_challenges',out,{E,G},{'error_metrics','geometry'});

end
function s=style(k)
if k==1,s='--';else,s='-';end
end
function [f,t]=canvas(r,c,w,h)
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 w/10 h/10],'Renderer','painters');
set(f,'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',9,'DefaultTextFontName','Times New Roman','DefaultTextFontSize',9,'DefaultAxesLineWidth',.7,'DefaultLegendFontName','Times New Roman','DefaultLegendFontSize',8,'DefaultLegendBox','off');
t=tiledlayout(f,r,c,'TileSpacing','loose','Padding','loose');
end
function panel(ax,letter)
box(ax,'off');grid(ax,'on');ax.GridAlpha=.10;ax.XMinorGrid='off';ax.YMinorGrid='off';
text(ax,0,1.02,['(' letter ')'],'Units','normalized','FontSize',10.5,'FontWeight','bold','VerticalAlignment','bottom','Clipping','off');
end
function condition(ax,str)
text(ax,1,1.02,str,'Units','normalized','FontSize',8,'HorizontalAlignment','right','VerticalAlignment','bottom','Clipping','off');
end
function savefigure(f,id,out,arrays,names)
aa=findall(f,'Type','axes');
for k=1:numel(aa)
 a=aa(k);a.GridColor=a.GridAlpha*a.GridColor+(1-a.GridAlpha)*[1 1 1];a.GridAlpha=1;
 a.MinorGridAlpha=1;a.XMinorGrid='off';a.YMinorGrid='off';
end
rr=findall(f,'Type','constantline');
for k=1:numel(rr),rr(k).Color=[.60 .60 .60];rr(k).Alpha=1;rr(k).Layer='bottom';end
drawnow;
for k=1:numel(aa)
 a=aa(k);a.XLimMode='manual';a.YLimMode='manual';a.ZLimMode='manual';
 a.XTickMode='manual';a.YTickMode='manual';a.ZTickMode='manual';
end
export_research_figure(f,id,arrays,names);close(f);
end
