function plot_four_channel_mechanism(stageRoot)
if nargin<1,stageRoot=fileparts(fileparts(mfilename('fullpath')));end
addpath(fullfile(stageRoot,'code'));
src=fullfile(stageRoot,'results','mechanism','formal');out=stageRoot;
A=readtable(fullfile(src,'channel_allocation.csv'),'TextType','string');
S=readtable(fullfile(src,'context_summary.csv'),'TextType','string');
E=readtable(fullfile(src,'interaction_contrasts.csv'),'TextType','string');
V=readtable(fullfile(src,'vertex_responses.csv'),'TextType','string');
channels=["p","m","Hb","Mb"];labs={'p','m','H_b','M_b'};
visual=figure_style();channelColors=visual.channelColors;lineStyles=visual.channelStyles;markers=visual.channelMarkers;
[f,t]=canvas(2,2,180,146);
for j=1:2
 q=["displacement","rotation"];a=A(A.geometry_id==3&A.load_fraction==1&A.quantity==q(j),:);
 ids=unique(a(:,{'soil_id','diameter_step','path_id'}),'rows');ids=sortrows(ids,{'soil_id','diameter_step'});
 values=zeros(height(ids),4);ticks=strings(height(ids),1);
 for k=1:height(ids)
  for ch=1:4,row=a(a.path_id==ids.path_id(k)&a.channel==channels(ch),:);values(k,ch)=100*row.signed_gap_scaled;end
  ticks(k)=sprintf('S%d %+g%%',ids.soil_id(k),100*ids.diameter_step(k));
 end
 ax=nexttile(t);b=bar(ax,values,'stacked');hold(ax,'on');
 for ch=1:4,b(ch).FaceColor=channelColors(ch,:);b(ch).EdgeColor=[.15 .15 .15];b(ch).LineWidth=.5;end
 yline(ax,0,'-','Color',[.4 .4 .4],'HandleVisibility','off');ylim(ax,[-110 110]);xticks(ax,1:height(ids));xticklabels(ax,ticks);xtickangle(ax,40);
 xlabel(ax,'Soil scenario and diameter change');panel(ax,char('a'+j-1));
 if j==1,ylabel(ax,'Displacement allocation / |\Delta v| (%)');else,ylabel(ax,'Rotation allocation / |\Delta\theta| (%)');end
 legend(ax,labs,'Location','southoutside','Orientation','horizontal','FontSize',8);
end
for g=[1 3]
 ax=nexttile(t);hold(ax,'on');a=A(A.soil_id==1&A.geometry_id==g&A.diameter_step==.1&A.quantity=="displacement",:);
 for ch=1:4
  b=sortrows(a(a.channel==channels(ch),:),'load_fraction');share=zeros(height(b),1);
  for k=1:height(b),share(k)=100*abs(b.allocation(k))/sum(abs(a.allocation(a.path_id==b.path_id(k))));end
  plot(ax,b.load_fraction,share,'Color',channelColors(ch,:),'LineStyle',lineStyles{ch},'Marker',markers{ch},'LineWidth',1.4,'MarkerSize',5,'DisplayName',labs{ch});
 end
 xlim(ax,[0 1.05]);ylim(ax,[0 100]);xticks(ax,[.1 .5 1]);xlabel(ax,'H/H_{ref}');ylabel(ax,'Absolute allocation share (%)');
 if g==1,panel(ax,'c');condition(ax,'Clay, G1');else,panel(ax,'d');condition(ax,'Clay, G3');end
 legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);
end
savefigure(f,'channel_updates',out,{A,S,E,V},{'channel_allocation','context_summary','interaction_contrasts','vertex_responses'});

[f,t]=canvas(2,2,180,143);
names=["displacement","rotation","fixed_moment","max_moment"];
for j=1:2
 ax=nexttile(t);hold(ax,'on');a=S(S.quantity==names(j),:);total=a.absolute_all_contrasts;
 orders=[a.first_order,a.second_order,a.third_order,a.fourth_order];
 for k=1:4
  value=100*orders(:,k)./total;
  [value,ind]=sort(value);scatter(ax,k+linspace(-.18,.18,numel(value))',value,18,visual.orderColors(k,:),markers{k},'HandleVisibility','off');
 end
 yline(ax,0,'-','Color',[.4 .4 .4]);xticks(ax,1:4);xticklabels(ax,{'1','2','3','4'});xlim(ax,[.5 4.5]);
 xlabel(ax,'Contrast order');panel(ax,char('a'+j-1));
 if j==1,ylabel(ax,'Signed displacement order sum (%)');else,ylabel(ax,'Signed rotation order sum (%)');end
end
ax=nexttile(t);hold(ax,'on');qlabs={'Displacement','Rotation','Fixed moment','Maximum moment'};
for j=1:4
 a=S(S.quantity==names(j),:);v=sort(min(1,max(0,a.cancellation_index)));
 stairs(ax,v,(1:numel(v))/numel(v)*100,'Color',visual.outputColors(j,:),'LineStyle',lineStyles{j},'LineWidth',1.4,'DisplayName',qlabs{j});
end
xlim(ax,[0 1]);ylim(ax,[0 102]);xlabel(ax,'Contrast cancellation index');ylabel(ax,'Cumulative contexts (%)');panel(ax,'c');
legend(ax,'Location','southoutside','NumColumns',2,'FontSize',8);
ax=nexttile(t);hold(ax,'on');a=S(S.quantity=="fixed_moment",:);
for soil=1:3
 b=a(a.soil_id==soil,:);scale=abs(b.H_N.*b.h_m);
 scatter(ax,100*b.absolute_all_contrasts./scale,100*abs(b.total_update)./scale,28,visual.soilColors(soil,:),markers{soil},'DisplayName',sprintf('S%d',soil));
end
lim=max(100*a.absolute_all_contrasts./abs(a.H_N.*a.h_m))*1.05;
plot(ax,[0 lim],[0 lim],':','Color',[.5 .5 .5],'HandleVisibility','off');xlim(ax,[0 lim]);ylim(ax,[0 lim]);
xlabel(ax,'Sum of absolute contrasts / |Hh| (%)');ylabel(ax,'Absolute net change / |Hh| (%)');panel(ax,'d');
legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);
savefigure(f,'interaction_orders',out,{A,S,E,V},{'channel_allocation','context_summary','interaction_contrasts','vertex_responses'});

end
function [f,t]=canvas(nr,nc,w,h)
f=figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 w/10 h/10],'Renderer','painters');
set(f,'DefaultAxesFontName','Times New Roman','DefaultAxesFontSize',9,'DefaultTextFontName','Times New Roman','DefaultTextFontSize',9,'DefaultAxesLineWidth',.7,'DefaultLineLineWidth',1.3);
t=tiledlayout(f,nr,nc,'TileSpacing','loose','Padding','loose');
end
function panel(ax,label)
box(ax,'off');grid(ax,'on');ax.GridAlpha=.11;ax.XMinorGrid='off';ax.YMinorGrid='off';
text(ax,0,1.02,['(' label ')'],'Units','normalized','FontSize',10.5,'FontWeight','bold','FontName','Times New Roman','HorizontalAlignment','left','VerticalAlignment','bottom','Clipping','off');
end
function condition(ax,label)
text(ax,1,1.02,label,'Units','normalized','FontSize',8.5,'FontName','Times New Roman','HorizontalAlignment','right','VerticalAlignment','bottom','Clipping','off');
end
function savefigure(f,id,out,arrays,names)
finish_figure_style(f);export_research_figure(f,id,arrays,names);close(f);
end
