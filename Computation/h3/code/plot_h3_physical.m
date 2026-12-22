function plot_h3_physical()
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results','physical');addpath(fullfile(fileparts(root),'plotting'));
S=readtable(fullfile(out,'physical_decision_summary.csv'),TextType='string');Q=readtable(fullfile(out,'physical_decisions.csv'),TextType='string');tests=["M1" "M2" "M3" "M7" "M9" "M10"];V=figure_style();colors=[V.models.M0;V.models.M1];
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',9,'defaultLegendFontName','Times New Roman','defaultLegendFontSize',8,'defaultAxesLineWidth',.7,'defaultLineLineWidth',1.4);
f=figure('Color','w','Units','centimeters','Position',[2 2 18 14],'Visible','off');t=tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
for k=1:3
 ax=nexttile;Y=zeros(6,2);for i=1:6,for j=1:2,models=["M0" "M1"];z=S(S.level=="test"&S.group==tests(i)&S.model==models(j)&S.criterion=="joint",:);if k==1,Y(i,j)=z.false_accept;elseif k==2,Y(i,j)=z.false_reject;else,Y(i,j)=z.evaluable;end,end,end
 if k<3,Y(2,2)=NaN;end
 h=bar(1:6,Y,'grouped');for j=1:2,h(j).FaceColor=colors(j,:);h(j).EdgeColor=colors(j,:);end;h(1).FaceColor=[1 .945 .79];h(1).LineStyle='--';h(1).LineWidth=1.15;
 if k<3,tops=[1.40 .27];text(2.18,tops(k),'NA','Color',colors(2,:),'HorizontalAlignment','center','FontSize',8);end
 labels=tests;labels(2)="M2*";xticks(1:6);xticklabels(labels);xlabel('Physical test');
 if k==1,ylabel('False acceptances');ylim([0 5.6]);yticks(0:5);lg=legend(h,{'M0 frozen diameter','M1 updated diameter'},'Orientation','horizontal','Box','off');lg.Layout.Tile='north';elseif k==2,ylabel('False rejections');ylim([0 2]);yticks(0:2);else,ylabel('Available predictions');ylim([0 10]);yticks([0 3 6 9]);end
 text(ax,0,1.02,['(' char('a'+k-1) ')'],'Units','normalized','FontSize',10.5,'FontWeight','bold','VerticalAlignment','bottom');box off;
end
ax=nexttile;hold on;for j=1:2,models=["M0" "M1"];ix=Q.model==models(j)&Q.criterion=="joint"&logical(Q.prediction_available);marks={'s','o'};if j==1,scatter(Q.observed_utilisation(ix),Q.predicted_utilisation(ix),25,colors(j,:),marks{j});else,scatter(Q.observed_utilisation(ix),Q.predicted_utilisation(ix),25,colors(j,:),marks{j},'filled');end,end
identity=plot([.5 1.5],[.5 1.5],'--','Color',[.42 .46 .50],'LineWidth',.85,'HandleVisibility','off');set(identity,'HandleVisibility','on');uistack(identity,'bottom');set(identity,'HandleVisibility','off');xline(1,':','Color',[.3 .3 .3]);yline(1,':','Color',[.3 .3 .3]);xlim([.5 1.5]);ylim([.5 1.5]);xlabel('Observed diagnostic utilisation');ylabel('Predicted diagnostic utilisation');text(ax,0,1.02,'(d)','Units','normalized','FontSize',10.5,'FontWeight','bold','VerticalAlignment','bottom');box off;
formal_reference_style(f);name='physical_screening';export_research_figure(f,name,{},{});close(f);

P=readtable(fullfile(out,'physical_paired_metrics.csv'),TextType='string');
f=figure('Color','w','Units','centimeters','Position',[2 2 18 14],'Visible','off');t=tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
for k=1:2
 ax=nexttile;Y=zeros(2,2);criteria=["displacement" "joint"];for i=1:2,for j=1:2,models=["M0" "M1"];z=P(P.criterion==criteria(i)&P.model==models(j),:);if k==1,Y(i,j)=z.false_accept;else,Y(i,j)=z.false_reject;end,end,end
 h=bar(1:2,Y,'grouped');for j=1:2,h(j).FaceColor=colors(j,:);h(j).EdgeColor=colors(j,:);end;h(1).FaceColor=[1 .945 .79];h(1).LineStyle='--';h(1).LineWidth=1.15;
 xticks(1:2);xticklabels({'Displacement','Joint'});xlabel('Diagnostic criterion on 45 paired targets');if k==1,ylabel('False acceptances');ylim([0 14]);else,ylabel('False rejections');ylim([0 3]);yticks(0:3);end
 text(ax,0,1.02,['(' char('a'+k-1) ')'],'Units','normalized','FontSize',10.5,'FontWeight','bold','VerticalAlignment','bottom');box off;
 if k==1,lg=legend(h,{'M0 frozen diameter','M1 updated diameter'},'Orientation','horizontal','Box','off');lg.Layout.Tile='north';end
end
ax=nexttile;Y=[54 0;45 9];h=bar(1:2,Y,'stacked');h(1).FaceColor=V.status.pass;h(2).FaceColor=V.status.unavailable;h(2).EdgeColor=[.4 .4 .4];xticks(1:2);xticklabels({'M0','M1'});ylim([0 60]);ylabel('Planned physical targets');xlabel('Reaction-diameter model');legend(h,{'Available','Abstain'},'Location','northoutside','Orientation','horizontal','Box','off');text(ax,0,1.02,'(c)','Units','normalized','FontSize',10.5,'FontWeight','bold','VerticalAlignment','bottom');box off;
ax=nexttile;dates=["01-07-2022" "03-03-2022" "24-08-2022" "29-04-2022"];Y=zeros(4,2);for i=1:4,for j=1:2,models=["M0" "M1"];z=S(S.level=="date_cluster"&S.group==dates(i)&S.model==models(j)&S.criterion=="joint",:);Y(i,j)=z.false_accept;end,end
h=bar(1:4,Y,'grouped');for j=1:2,h(j).FaceColor=colors(j,:);h(j).EdgeColor=colors(j,:);end;h(1).FaceColor=[1 .945 .79];h(1).LineStyle='--';h(1).LineWidth=1.15;
xticks(1:4);xticklabels({'C1 (27)','C2 (9)','C3 (9)','C4 (9)'});ylim([0 6]);ylabel('False acceptances under joint criterion');xlabel('Date cluster and planned target count');text(ax,0,1.02,'(d)','Units','normalized','FontSize',10.5,'FontWeight','bold','VerticalAlignment','bottom');box off;
formal_reference_style(f);name='physical_tradeoffs';export_research_figure(f,name,{},{});close(f);
end
function formal_reference_style(f)
guides=findall(f,'Type','constantline');for k=1:numel(guides),guides(k).Alpha=1;guides(k).Color=[.60 .60 .60];guides(k).Layer='bottom';end
drawnow;ax=findall(f,'Type','axes');for k=1:numel(ax),set(ax(k),'XLimMode','manual','YLimMode','manual','ZLimMode','manual','XTickMode','manual','YTickMode','manual','ZTickMode','manual');end
end
