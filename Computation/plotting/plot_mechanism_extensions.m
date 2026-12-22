function plot_mechanism_extensions(stageRoot)
if nargin<1,stageRoot=fileparts(fileparts(mfilename('fullpath')));end
src=fullfile(stageRoot,'results','core','formal');out=stageRoot;
A=readtable(fullfile(src,'mechanism_depth_profiles.csv'),'TextType','string');
B=readtable(fullfile(src,'equilibrium_channel_balances.csv'),'TextType','string');
X=readtable(fullfile(src,'path_states.csv'),'TextType','string');
P=readtable(fullfile(src,'prediction_results.csv'),'TextType','string');
E=readtable(fullfile(src,'reaction_path_summary.csv'),'TextType','string');
V=figure_style();profileMarks={'s','none','o'};profileFace={'white',V.intermediate,V.models.M1};
soils={'Clay','Sand 55%','Sand 85%'};colors={V.models.M0,V.intermediate,V.models.M1};ls={'--',':','-'};ss=[0 .5 1];labs={'M0','Intermediate','M1'};reg=struct([]);

[f,t]=canvas(2,3,180,138);
for row=1:2
 for soil=1:3
  ax=nexttile(t);hold(ax,'on');
  for k=1:3
   a=sortrows(A(A.soil_id==soil&A.diameter_step==.1&A.path_s==ss(k),:),'z_m');
   if row==1,v=a.p_mobilization;else,v=a.m_N./a.H_N;end
   plot(ax,v,a.z_over_L,'Color',colors{k},'LineStyle',ls{k},'Marker',profileMarks{k},'MarkerIndices',unique(round(linspace(1,numel(v),7))),'MarkerFaceColor',profileFace{k},'MarkerSize',3.5,'LineWidth',1.4,'DisplayName',labs{k});
  end
  set(ax,'YDir','reverse');ylim(ax,[0 1]);ylabel(ax,'z/L');
  if row==1,xlim(ax,[-1.05 1.05]);xticks(ax,[-1 0 1]);xlabel(ax,'p / p_{ult}');else,xlabel(ax,'m / H');end
  panel(ax,char('a'+(row-1)*3+soil-1),soils{soil});
  if row==2&&soil==2,legend(ax,'Location','southoutside','Orientation','horizontal');end
 end
end
reg=finish(reg,f,'reaction_profiles',out,{A},{'depth_profiles'},'Depth-resolved reaction mobilization and branch changes');

[f,t]=canvas(2,3,180,138);
for row=1:2
 for soil=1:3
  ax=nexttile(t);hold(ax,'on');
  for k=1:3
   a=sortrows(A(A.soil_id==soil&A.diameter_step==.1&A.path_s==ss(k),:),'z_m');
   if row==1,b=sortrows(A(A.soil_id==soil&A.diameter_step==.1&A.path_s==0,:),'z_m');v=100*(a.M_Nm-b.M_Nm)./(a.H_N.*a.h_m);else,v=a.v_m./a.D_actual_m;end
   plot(ax,v,a.z_over_L,'Color',colors{k},'LineStyle',ls{k},'Marker',profileMarks{k},'MarkerIndices',unique(round(linspace(1,numel(v),7))),'MarkerFaceColor',profileFace{k},'MarkerSize',3.5,'LineWidth',1.4,'DisplayName',labs{k});
  end
  set(ax,'YDir','reverse');ylim(ax,[0 1]);ylabel(ax,'z/L');
  if row==1,xlabel(ax,'\DeltaM / (Hh) (%)');else,xlabel(ax,'v / D');end
  panel(ax,char('a'+(row-1)*3+soil-1),soils{soil});
  if row==2&&soil==2,legend(ax,'Location','southoutside','Orientation','horizontal');end
 end
end
reg=finish(reg,f,'response_profiles',out,{A},{'depth_profiles'},'Bending and displacement redistribution under a fixed beam and load');

[f,t]=canvas(2,2,180,134);mk={'o','s','^'};
for j=1:2
 ax=nexttile(t);hold(ax,'on');
 for soil=1:3
  a=P(P.method=="FRC2"&P.soil_id==soil&P.quantity=="max_moment",:);
  shifts=zeros(height(a),1);
  for n=1:height(a),b=sortrows(X(X.path_id==a.path_id(n)&X.quantity=="max_moment",:),'path_s');shifts(n)=(b.peak_depth_m(end)-b.peak_depth_m(1))/a.L_m(n);end
  if j==1,v=100*a.diameter_step;y=100*shifts;else,v=100*shifts;y=100*a.output_scaled_error;end
  scatter(ax,v,y,25,V.soilColors(soil,:),mk{soil},'DisplayName',soils{soil});
 end
 if j==1,xlabel(ax,'Diameter change (%)');ylabel(ax,'Peak-depth shift (% of L)');xlim(ax,[-11 11]);ylim(ax,[-2.5 3]);else,xlabel(ax,'Peak-depth shift (% of L)');ylabel(ax,'Peak moment error (%)');set(ax,'YScale','log');end
 panel(ax,char('a'+j-1),'');if j==2,legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);end
end
ax=nexttile(t);hold(ax,'on');
for j=1:2
 if j==1,q="fixed_moment";label='Fixed section';mark='o';else,q="max_moment";label='Moving maximum';mark='s';end
 a=sortrows(P(P.quantity==q&P.method=="FRC2",:),'path_id');b=sortrows(P(P.quantity==q&P.method=="T1",:),'path_id');
 scatter(ax,max(100*b.output_scaled_error,1e-12),max(100*a.output_scaled_error,1e-12),25,V.outputColors(j+2,:),mark,'DisplayName',label);
end
set(ax,'XScale','log','YScale','log');xticks(ax,10.^(-12:2:2));xlabel(ax,'T1 moment error (%)');ylabel(ax,'FRC2 moment error (%)');panel(ax,'c','');legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);
ax=nexttile(t);hold(ax,'on');
for j=1:2
 if j==1,ids=E.path_id(E.any_saturation_branch_change==0);label='Unchanged branch set';style='--';else,ids=E.path_id(E.any_saturation_branch_change==1);label='Changed branch set';style='-';end
 a=P(P.method=="FRC2"&P.quantity=="max_moment"&ismember(P.path_id,ids),:);v=sort(100*a.output_scaled_error);
 stairs(ax,max(v,1e-12),100*(1:numel(v))/numel(v),'Color',V.qualitative(j,:),'LineStyle',style,'LineWidth',1.3,'DisplayName',label);
end
set(ax,'XScale','log');xlabel(ax,'Peak moment error (%)');ylabel(ax,'Cumulative cases (%)');panel(ax,'d','');legend(ax,'Location','southoutside','Orientation','vertical','FontSize',8);
reg=finish(reg,f,'moving_peak',out,{P,X,E},{'predictions','peak_paths','branch_changes'},'Moving-output locations and constitutive branch diagnostics');

[f,t]=canvas(2,3,180,138);bls=V.channelStyles;bmk=V.channelMarkers;bcol=V.channelColors;
for row=1:2
 for soil=1:3
  ax=nexttile(t);hold(ax,'on');a=sortrows(B(B.soil_id==soil&B.diameter_step==.1,:),'path_s');
  if row==1,y=[a.integral_p_N a.Hb_N]./a.H_N;names={'Distributed p','Base H_b'};channels=[1 3];else,y=[a.integral_zp_Nm a.integral_m_Nm a.toe_force_moment_Nm a.Mb_Nm]./a.Mext_Nm;names={'Moment of p','Distributed m','Moment of H_b','Base M_b'};channels=1:4;end
  for k=1:size(y,2),plot(ax,a.path_s,100*y(:,k),'Color',bcol(channels(k),:),'LineStyle',bls{channels(k)},'Marker',bmk{channels(k)},'LineWidth',1.2,'DisplayName',names{k});end
  xlabel(ax,'Update-path coordinate');
  if row==1,ylabel(ax,'Force balance contribution (%)');else,ylabel(ax,'Moment balance contribution (%)');end
  panel(ax,char('a'+(row-1)*3+soil-1),soils{soil});
  if soil==2,legend(ax,'Location','southoutside','Orientation','horizontal','NumColumns',2,'FontSize',8);end
 end
end
reg=finish(reg,f,'equilibrium_balance',out,{B},{'channel_balances'},'Signed force and moment balance contributions along finite updates');

end
function [f,t]=canvas(nr,nc,w,h)
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 w/10 h/10],'Renderer','painters');set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman','DefaultAxesFontSize',9,'DefaultTextFontSize',9,'DefaultLegendFontSize',8);t=tiledlayout(f,nr,nc,'TileSpacing','loose','Padding','loose');
end
function panel(ax,letter,condition)
set(ax,'FontName','Times New Roman','FontSize',9,'LineWidth',.75,'Box','off','TickDir','out');grid(ax,'on');ax.GridAlpha=.11;ax.XMinorGrid='off';ax.YMinorGrid='off';
text(ax,0,1.015,['(' letter ')'],'Units','normalized','FontName','Times New Roman','FontSize',10.5,'FontWeight','bold','Clipping','off','VerticalAlignment','bottom');
if ~isempty(condition),text(ax,1,1.015,condition,'Units','normalized','HorizontalAlignment','right','VerticalAlignment','bottom','FontName','Times New Roman','FontSize',8.5,'Clipping','off');end
end
function reg=finish(reg,f,id,out,tables,names,purpose)
finish_figure_style(f);
export_research_figure(f,id,tables,names);
reg=[reg;struct('figure_id',string(id),'purpose',string(purpose))];
close(f);
end
