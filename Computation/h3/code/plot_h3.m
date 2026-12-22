function plot_h3()
root=fileparts(fileparts(mfilename('fullpath')));out=fullfile(root,'results','formal');figdir=fileparts(root);addpath(fullfile(figdir,'plotting'));
M=readtable(fullfile(out,'decision_metrics.csv'),TextType='string');
F=readtable(fullfile(out,'features.csv'),TextType='string');
R=readtable(fullfile(out,'reference.csv'),TextType='string');
refok=all(isfinite([R.v_ref_m R.theta_ref_rad]),2)&R.relative_residual<1e-9;
known=all(isfinite([F.v_two_m F.theta_two_rad]),2);
B=readtable(fullfile(out,'baseline_metrics.csv'),TextType='string');
V=figure_style();colors=V.geometryColors;policyColors=V.policyColors;
modelColors=[V.models.M0;V.models.FRC1;V.models.FRC2];
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman','defaultAxesFontSize',9,'defaultLegendFontName','Times New Roman','defaultLegendFontSize',8,'defaultAxesLineWidth',.7,'defaultLineLineWidth',1.4);
u=max(abs([R.v_ref_m R.theta_ref_rad])./[.2 deg2rad(.5)],[],2);v=max(abs([F.v_two_m F.theta_two_rad])./[.2 deg2rad(.5)],[],2);v0=max(abs([F.v_frozen_m F.theta_frozen_rad])./[.2 deg2rad(.5)],[],2);
f=newfig();t=tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
ax=nexttile;hold on;Y=zeros(4,3);for g=1:4,for j=1:3,names=["M0" "FRC1" "FRC2"];Y(g,j)=B.false_accept(B.geometry_id==g&B.method==names(j));end,end
h=bar(1:4,Y,'grouped');for j=1:3,h(j).FaceColor=modelColors(j,:);h(j).EdgeColor=modelColors(j,:);end;h(1).FaceColor=[1 .945 .79];h(1).LineStyle='--';h(1).LineWidth=1.15;h(2).LineStyle='-.';
xlabel('Nominal geometry group');ylabel('False acceptances');ylim([0 2.8]);xticks(1:4);xticklabels({'N1','N2','N3','N4'});yticks(0:2);legend(h,{'M0','FRC1','FRC2'},'Location','southoutside','Orientation','horizontal','Box','off');tag(ax,'a');
ax=nexttile;counts=zeros(4,3);for g=1:4,ix=F.geometry_id==g;counts(g,:)=[sum(ix&refok&u<1),sum(ix&refok&u>=1),sum(ix&~refok)];end
h=bar(1:4,counts,'stacked');h(1).FaceColor=V.status.pass;h(2).FaceColor=V.status.reject;h(3).FaceColor=V.status.unavailable;
ylim([0 54]);xticks(1:4);xticklabels({'N1','N2','N3','N4'});xlabel('Nominal geometry group');ylabel('Planned candidates');legend(h,{'Pass','Reject','Unresolved'},'Location','southoutside','Orientation','horizontal','Box','off');tag(ax,'b');
ax=nexttile;hold on;marks={'o','s','^','d'};hh=gobjects(4,1);for g=1:4,ix=F.geometry_id==g&refok&known;hh(g)=scatter(u(ix),v(ix),20,colors(g,:),marks{g});end
identity=plot([.01 20],[.01 20],'--','Color',[.42 .46 .50],'LineWidth',.85,'HandleVisibility','off');set(identity,'HandleVisibility','on');uistack(identity,'bottom');set(identity,'HandleVisibility','off');xline(1,':','Color',[.3 .3 .3]);yline(1,':','Color',[.3 .3 .3]);set(ax,'XScale','log','YScale','log');xlim([.01 20]);ylim([.01 20]);xlabel('Reference utilisation');ylabel('FRC2 utilisation');legend(hh,{'N1','N2','N3','N4'},'Location','southoutside','Orientation','horizontal','Box','off');tag(ax,'c');
ax=nexttile;hold on;for g=1:4,ix=F.geometry_id==g&refok&isfinite(v0);scatter(u(ix),v0(ix),20,colors(g,:),marks{g});end
identity=plot([.5 1.5],[.5 1.5],'--','Color',[.42 .46 .50],'LineWidth',.85,'HandleVisibility','off');set(identity,'HandleVisibility','on');uistack(identity,'bottom');set(identity,'HandleVisibility','off');xline(1,':','Color',[.3 .3 .3]);yline(1,':','Color',[.3 .3 .3]);xlim([.5 1.5]);ylim([.5 1.5]);xlabel('Reference utilisation');ylabel('M0 utilisation');tag(ax,'d');
savefigs(f,figdir,'screening_evidence');

f=newfig();t=tiledlayout(2,2,'Padding','compact','TileSpacing','loose');
for g=1:4
 ax=nexttile;hold on;budgets=unique(M.budget);lo=zeros(size(budgets));hi=lo;av=lo;
 for j=1:numel(budgets),ix=M.geometry_id==g&M.policy=="random"&M.budget==budgets(j);q=M.total_s(ix);lo(j)=min(q);hi(j)=max(q);av(j)=mean(q);end
 fill([budgets;flipud(budgets)],[lo;flipud(hi)],.14*policyColors(3,:)+.86,'FaceAlpha',1,'EdgeColor','none','HandleVisibility','off');
 h3=plot(budgets,av,'-.^','Color',policyColors(3,:),'MarkerSize',4);
 ix=M.geometry_id==g&M.policy=="correction_risk";h1=plot(M.budget(ix),M.total_s(ix),'-o','Color',policyColors(1,:),'MarkerSize',4);
 ix=M.geometry_id==g&M.policy=="margin";h2=plot(M.budget(ix),M.total_s(ix),'--s','Color',policyColors(2,:),'MarkerSize',4);
 full=M.solve_all_s(find(M.geometry_id==g,1));h4=yline(full,':','Color',[34 34 34]/255,'LineWidth',1.4);
 costs=[M.total_s(M.geometry_id==g);full];yl=[min(costs) max(costs)];yp=.035*max(diff(yl),eps);ylim(yl+[-yp yp]);
 xlabel('Attempted reference queries per 48 candidates');ylabel('Total measured cost (s)');xlim([-1 49]);xticks([0 8 16 24 48]);tag(ax,char('a'+g-1));
 if g==1,lg=legend([h1 h2 h3 h4],{'Correction risk','Margin','Random mean and range','Solve all'},'Orientation','horizontal','Box','off');lg.Layout.Tile='north';end
end
savefigs(f,figdir,'query_cost');

A=readtable(fullfile(root,'results','mesh80','reference.csv'),TextType='string');Q=readtable(fullfile(root,'results','mesh80_tol1e8','reference.csv'),TextType='string');
assert(isequal(R.id,Q.id));valid=isfinite(R.v_ref_m)&isfinite(Q.v_ref_m);ev=abs(R.v_ref_m-Q.v_ref_m)./abs(Q.v_ref_m);et=abs(R.theta_ref_rad-Q.theta_ref_rad)./abs(Q.theta_ref_rad);
u80=max(abs([Q.v_ref_m Q.theta_ref_rad])./[.2 deg2rad(.5)],[],2);
mesh=table(F.id,F.geometry_id,valid,ev,et,u,u80,'VariableNames',{'id','geometry_id','jointly_available','relative_displacement_change','relative_rotation_change','utilisation40','utilisation80'});
f=newfig();t=tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
ax=nexttile;hold on;means=zeros(numel(budgets),3);for j=1:3,names=["correction_risk" "margin" "random"];av=zeros(size(budgets));lo=av;hi=av;for b=1:numel(budgets),ix=M.geometry_id==1&M.policy==names(j)&M.budget==budgets(b);z=M.joint_evaluable(ix);av(b)=mean(z);lo(b)=min(z);hi(b)=max(z);end
 means(:,j)=av;
end
fill([budgets;flipud(budgets)],[lo;flipud(hi)],.14*policyColors(3,:)+.86,'FaceAlpha',1,'EdgeColor','none','HandleVisibility','off');
for j=1:3,styles={'-o','--s','-.^'};hh(j)=plot(budgets,means(:,j),styles{j},'Color',policyColors(j,:),'MarkerSize',4);end
yline(38,':','Color',[34 34 34]/255);xlim([-1 49]);ylim([35.5 38.3]);yticks(36:38);xticks([0 8 16 24 48]);xlabel('Attempted reference queries');ylabel('Jointly evaluable candidates in N1');lg=legend(hh(1:3),{'Correction risk','Margin','Random'},'Location','southoutside','Orientation','horizontal','Box','off');lg.ItemTokenSize=[17,12];tag(ax,'a');
ax=nexttile;hold on;for g=1:4,ix=F.geometry_id==g&valid;hg(g)=scatter(u(ix),ev(ix)*100,22,colors(g,:),marks{g});end
set(ax,'XScale','log','YScale','log');xlabel('Reference utilisation');ylabel('Displacement mesh change (%)');legend(hg,{'N1','N2','N3','N4'},'Location','southoutside','Orientation','horizontal','Box','off');tag(ax,'b');
ax=nexttile;hold on;for g=1:4,ix=F.geometry_id==g&valid;hg(g)=scatter(u(ix),et(ix)*100,22,colors(g,:),marks{g});end
set(ax,'XScale','log','YScale','log');xlabel('Reference utilisation');ylabel('Rotation mesh change (%)');legend(hg,{'N1','N2','N3','N4'},'Location','southoutside','Orientation','horizontal','Box','off');tag(ax,'c');
ax=nexttile;Y=zeros(4,3);for g=1:4,ix=F.geometry_id==g;Y(g,:)=[sum(ix&isfinite(R.v_ref_m)),sum(ix&isfinite(A.v_ref_m)),sum(ix&isfinite(Q.v_ref_m))];end
h=bar(1:4,Y,'grouped');for j=1:3,h(j).FaceColor=V.meshColors(j,:);end
xticks(1:4);xticklabels({'N1','N2','N3','N4'});ylim([0 54]);xlabel('Nominal geometry group');ylabel('Converged reference candidates');legend(h,{'40 elements, 10^{-9}','80 elements, 10^{-9}','80 elements, 10^{-8}'},'Location','southoutside','FontSize',8,'Box','off');tag(ax,'d');
savefigs(f,figdir,'coverage_mesh');

K=readtable(fullfile(out,'capacity_bounds.csv'),TextType='string');K40=K(K.elements==40,:);assert(isequal(K40.id,F.id));
f=newfig();f.Position(4)=8.5;t=tiledlayout(1,2,'Padding','compact','TileSpacing','compact');
ax=nexttile;hold on;for s=1:3,ix=F.soil_id==s;hh(s)=scatter(K40.force_N(ix)./K40.force_bound_N(ix),abs(K40.requested_generalized_moment_Nm(ix))./abs(K40.lower_moment_Nm(ix)),24,V.soilColors(s,:),marks{s});end
yline(1,':','Color',[.25 .25 .25]);xlabel('Force / symmetric force bound');ylabel('Moment / adverse moment bound');legend(hh(1:3),{'Clay','Sand, d_r = 0.55','Sand, d_r = 0.85'},'Location','northwest','Box','off');tag(ax,'a');
ax=nexttile;hold on;ix=~K40.reference_available;bad=K40(ix,:);bad80=K(K.elements==80,:);assert(isequal(bad.id,bad80.id));
h=bar((1:height(bad))',[bad.moment_deficit_Nm bad80.moment_deficit_Nm]/1e6,'grouped');h(1).FaceColor=V.meshSizeColors(1,:);h(2).FaceColor=V.meshSizeColors(2,:);xlabel('Capacity-excluded candidate');ylabel('Moment beyond relaxed bound (MN m)');xticks(1:10);legend(h,{'40 elements','80 elements'},'Location','northoutside','Orientation','horizontal','Box','off');tag(ax,'b');
savefigs(f,figdir,'capacity_certificate');
end
function f=newfig()
f=figure('Color','w','Units','centimeters','Position',[2 2 18 14],'Visible','off');
end
function tag(ax,letter)
text(ax,0,1.02,['(' letter ')'],'Units','normalized','FontWeight','bold','FontSize',10.5,'VerticalAlignment','bottom');box(ax,'off');grid(ax,'off');
end
function savefigs(f,folder,name)
guides=findall(f,'Type','constantline');for k=1:numel(guides),guides(k).Alpha=1;guides(k).Color=[.60 .60 .60];guides(k).Layer='bottom';end
drawnow;ax=findall(f,'Type','axes');for k=1:numel(ax),set(ax(k),'XLimMode','manual','YLimMode','manual','ZLimMode','manual','XTickMode','manual','YTickMode','manual','ZTickMode','manual');end
export_research_figure(f,name,{},{});close(f);
end
