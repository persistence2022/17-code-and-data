function plot_external_evidence(stageRoot)
if nargin<1,stageRoot=fileparts(fileparts(mfilename('fullpath')));end
addpath(fullfile(stageRoot,'code'));
src=fullfile(stageRoot,'results','external','laser');out=stageRoot;
P=readtable(fullfile(src,'external_predictions.csv'),'TextType','string');
S=readtable(fullfile(src,'external_test_summary.csv'),'TextType','string');
M=readtable(fullfile(src,'sensor_predictions.csv'),'TextType','string');
Q=readtable(fullfile(stageRoot,'sensitivity','reference','Li_all_tests_moment_force_consistency.csv'),'TextType','string');
R1=readtable(fullfile(stageRoot,'reference','Li2022_SI','T1_observations.csv'),'TextType','string');
R7=readtable(fullfile(stageRoot,'reference','Li2022_SI','T7_observations.csv'),'TextType','string');
V=figure_style();testColors=V.qualitative([4 6 7 3 2 5 1],:);neutral=V.observed;grey=V.reference;qc=testColors(1,:);reg=struct([]);

[f,t]=canvas(2,2,180,145);
groups={['T7';'T5'],['T4';'T6']};
for k=1:2
 ax=nexttile(t);hold(ax,'on');
 for j=1:2
  id=string(groups{k}(j,:));a=sortrows(P(P.test_id==id,:),'H_N');mk={'o','s'};st={'-','--'};
  testColor=testColors(str2double(extractAfter(id,"T")),:);
  plot(ax,a.H_N/1e6,a.predicted_laser1_m,'Color',testColor,'LineStyle',st{j},'LineWidth',1.4,'DisplayName',[char(id) ' model']);
  scatter(ax,a.H_N/1e6,a.observed_laser1_m,28,testColor,mk{j},'DisplayName',[char(id) ' observed']);
  if ismember('response_in_pisa_domain',P.Properties.VariableNames)
   bad=ismember(lower(string(a.response_in_pisa_domain)),["false","0"]);
   scatter(ax,a.H_N(bad)/1e6,a.predicted_laser1_m(bad),44,testColor,'x','LineWidth',1.2,'HandleVisibility','off');
  end
 end
 xlabel(ax,'Horizontal force (MN)');ylabel(ax,'Laser 1 displacement (m)');panel(ax,char('a'+k-1),'');
 legend(ax,'Location','southoutside','Orientation','horizontal','NumColumns',2,'FontSize',8);
end
ax=nexttile(t);hold(ax,'on');ids=["T7","T5","T1","T4","T2","T3","T6"];vals=nan(1,7);
for j=1:7,a=S(S.test_id==ids(j),:);vals(j)=100*a.scaled_RMSE;end
for j=1:7,col=testColors(str2double(extractAfter(ids(j),"T")),:);if isfinite(vals(j)),bar(ax,j,vals(j),.8,'FaceColor',col,'EdgeColor','none');end,end
for j=[5 6],text(ax,j,4,'NA','Color',[.18 .22 .30],'HorizontalAlignment','center','FontSize',8);end
xticks(ax,1:7);xticklabels(ax,ids);ylabel(ax,'Scaled RMSE (%)');ylim(ax,[0 55]);panel(ax,'c','');
ax=nexttile(t);hold(ax,'on');patch(ax,[2 6 6 2],[5 5 15 15],[.94 .94 .94],'EdgeColor','none','HandleVisibility','off');
for j=[1 2 4 5 6 7]
 a=S(S.test_id==ids(j),:);
 if a.complete,mark='o';else,mark='x';end;color=testColors(str2double(extractAfter(ids(j),"T")),:);
 scatter(ax,a.L_D,a.h_D,50,color,mark,'LineWidth',1.3);
 label=ids(j);if label=="T7",label="T1 / T7";end
 text(ax,a.L_D+.30,a.h_D+.15,char(label),'FontName','Times New Roman','FontSize',8.5);
end
xlim(ax,[2 10]);ylim(ax,[4 16]);xticks(ax,[3 5 7 9]);yticks(ax,[5 10 15]);xlabel(ax,'L/D');ylabel(ax,'h/D');panel(ax,'d','');
reg=finish(reg,f,'supporting_physical_transfer',out,{P,S},{'experimental_predictions','test_summary'},'Fixed-parameter experimental transfer and model applicability');

[f,t]=canvas(2,2,180,140);
ax=nexttile(t);hold(ax,'on');
for j=1:7
 a=Q(Q.test_id=="T"+j,:);if j==1,col=qc;mk='d';else,col=grey;mk='o';end
 scatter(ax,a.Hh_Nm/1e6,a.source_M_numeric_Nm/1e6,27,col,mk,'HandleVisibility','off');
end
lim=max([Q.Hh_Nm;Q.source_M_numeric_Nm])/1e6;plot(ax,[0 lim],[0 lim],':','Color',[.6 .6 .6],'HandleVisibility','off');
scatter(ax,nan,nan,27,qc,'d','DisplayName','Test 1');scatter(ax,nan,nan,27,grey,'o','DisplayName','Other tests');
xlabel(ax,'Measured force times h (MN m)');ylabel(ax,'Strain-derived moment (MN m)');panel(ax,'a','');legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);
ax=nexttile(t);hold(ax,'on');
for j=1:7,a=Q(Q.test_id=="T"+j,:);col=grey;marker='o';if j==1,col=qc;marker='d';end;scatter(ax,j+linspace(-.12,.12,height(a))',a.M_over_Hh,25,col,marker);end
yline(ax,1,':','Color',[.6 .6 .6],'HandleVisibility','off');xticks(ax,1:7);xticklabels(ax,compose('T%d',1:7));ylabel(ax,'Source moment / (Hh)');panel(ax,'b','');
ax=nexttile(t);hold(ax,'on');
plot(ax,R1.force_N/1e6,R1.laser_1_m,'Color',qc,'LineStyle','--','LineWidth',1.1,'DisplayName','Test 1');
plot(ax,R7.force_N/1e6,R7.laser_1_m,'Color',testColors(7,:),'LineWidth',1.1,'DisplayName','Test 7');
xlabel(ax,'Horizontal force (MN)');ylabel(ax,'Laser 1 displacement (m)');panel(ax,'c','');legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);
ax=nexttile(t);hold(ax,'on');
plot(ax,R7.time_s,R7.force_N/1e6,'Color',testColors(7,:),'LineWidth',1.2,'DisplayName','Raw sequence');a=Q(Q.test_id=="T7",:);
scatter(ax,a.source_time_s,a.source_force_N/1e6,35,neutral,'o','DisplayName','Selected states');
xline(ax,max(R7.time_s),':','Color',[.5 .5 .5],'HandleVisibility','off');xlabel(ax,'Acquisition time (s)');ylabel(ax,'Horizontal force (MN)');panel(ax,'d','Test 7');legend(ax,'Location','southoutside','Orientation','vertical','FontSize',8);
reg=finish(reg,f,'observation_consistency',out,{Q,R1,R7},{'moment_force_consistency','test1_raw_observations','test7_raw_observations'},'Source load consistency and time-coverage checks');

[f,t]=canvas(2,2,180,168);ids=["T7","T5","T4","T6"];
laserHeights=[4 8 20 41 61];laserMarkers={'o','s','^','d','x'};
for j=1:4
 ax=nexttile(t);hold(ax,'on');a=M(M.test_id==ids(j)&M.source_channel_usable==1&M.model_status=="ok",:);sensors=unique(a.sensor_id,'stable');
 vv=[a.observed_displacement_m;a.predicted_displacement_m];lim=[min([0;vv])-.025*max(vv),max(vv)*1.06];
 plot(ax,lim,lim,':','Color',[.6 .6 .6],'HandleVisibility','off');
 for k=1:numel(sensors)
  b=a(a.sensor_id==sensors(k),:);sensorId=lower(strtrim(sensors(k)));color=neutral;
  if contains(sensorId,["piston","actuator"])
   color=V.sensorColors(6,:);marker='+';
  else
   markerIndex=find(abs(b.height_above_ground_m(1)-laserHeights)<1e-6,1);assert(~isempty(markerIndex),'Unrecognised sensor channel %s',sensorId);
   marker=laserMarkers{markerIndex};color=V.sensorColors(markerIndex,:);
  end
  scatter(ax,b.observed_displacement_m,b.predicted_displacement_m,27,color,marker,'DisplayName',sprintf('%s, %g m',strrep(strrep(char(sensors(k)),'laser','Laser '),'actuator','Actuator'),b.height_above_ground_m(1)));
 end
 xlim(ax,lim);ylim(ax,lim);xlabel(ax,'Observed displacement (m)');ylabel(ax,'Predicted displacement (m)');panel(ax,char('a'+j-1),char(ids(j)));
 legend(ax,'Location','southoutside','Orientation','horizontal','NumColumns',2,'FontSize',8);
end
reg=finish(reg,f,'sensor_consistency',out,{M},{'sensor_predictions'},'Multi-height displacement predictions without additional fitting');

end
function [f,t]=canvas(nr,nc,w,h)
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 w/10 h/10],'Renderer','painters');set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman','DefaultAxesFontSize',9,'DefaultTextFontSize',9,'DefaultLegendFontSize',8);t=tiledlayout(f,nr,nc,'TileSpacing','loose','Padding','loose');
end
function panel(ax,letter,label)
set(ax,'FontName','Times New Roman','FontSize',9,'LineWidth',.75,'Box','off','TickDir','out');grid(ax,'on');ax.GridAlpha=.11;ax.XMinorGrid='off';ax.YMinorGrid='off';
text(ax,0,1.015,['(' letter ')'],'Units','normalized','FontName','Times New Roman','FontSize',10.5,'FontWeight','bold','Clipping','off','VerticalAlignment','bottom');
if ~isempty(label),text(ax,1,1.015,label,'Units','normalized','HorizontalAlignment','right','VerticalAlignment','bottom','FontName','Times New Roman','FontSize',8.5,'Clipping','off');end
end
function reg=finish(reg,f,id,out,tables,names,purpose)
finish_figure_style(f);
export_research_figure(f,id,tables,names);
reg=[reg;struct('figure_id',string(id),'purpose',string(purpose))];
close(f);
end
