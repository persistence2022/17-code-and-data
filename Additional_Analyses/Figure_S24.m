function Figure_S24(data,folder)
if nargin<2,folder=pwd;end
previous=path;
restore=onCleanup(@()path(previous));
addpath(fullfile(data,'Computation','plotting'));
style=figure_style();
A=readtable(fullfile(data,'Additional_Analyses','diameter_ranking.csv'),'TextType','string');
R=readtable(fullfile(data,'Additional_Analyses','threshold.csv'),'TextType','string');
A=A(A.peak=="gauss" & A.elements==40 & A.levels==40 & abs(A.tolerance-1e-8)<1e-14,:);
R=R(R.peak=="gauss" & R.levels==10 & abs(R.tolerance-1e-7)<1e-14 & R.load_fraction>=.480 & R.load_fraction<=.495,:);
assert(height(A)==168 && height(R)==54);
W=510;H=378;
f=figure('Visible','off','Units','points','Position',[40 40 W H],'Color','w','Renderer','painters');
set(f,'PaperUnits','points','PaperSize',[W H],'PaperPosition',[0 0 W H],'PaperPositionMode','manual');
ink=[.10 .18 .28];ref=[.38 .44 .52];
paths=["S2_G3_H2_D1" "S3_G2_H2_D1"];
sizes=[40 80 160];
embed=[3.7 4.6];heightRatio=[8 10];
meshColor=[style.meshSizeColors;style.qualitative(4,:)];
for j=1:4
    L=54+247*mod(j-1,2);
    T=41+187*(j<=2);
    ax=axes(f,'Units','points','Position',[L T 190 120],'FontName',style.font,...
        'FontSize',9.2,'Box','on','LineWidth',.72,'XColor',ink,'YColor',ink,...
        'TickDir','out','TickLength',[.019 .019],'Layer','bottom');
    hold(ax,'on');ax.YGrid='on';ax.GridAlpha=.18;
    if j<=2
        xlim(ax,[.286 .814]);xticks(ax,.3:.1:.8);xtickformat(ax,'%.1f');
        ylim(ax,[.48 1.85]);yticks(ax,.6:.2:1.8);ytickformat(ax,'%.1f');
        plot(ax,ax.XLim,[1 1],'--','Color',ref,'LineWidth',.85);
        density=[.60 .60 .80 .80];offset=[-.05 .05 -.05 .05];
        fmt={'-s','--s','-^','--^'};
        label={'60%, −5%','60%, +5%','80%, −5%','80%, +5%'};
        h=gobjects(1,4);
        for k=1:4
            ix=abs(A.L_m./A.D0_m-embed(j))<1e-10 & abs(A.h_m./A.D0_m-heightRatio(j))<1e-10 & ...
                abs(A.Dr-density(k))<1e-10 & abs(A.diameter_step-offset(k))<1e-10;
            t=sortrows(A(ix,:),'load_fraction');
            audit_series(t,(12:32)'/40,ax);
            col=style.soilColors(1+ceil(k/2),:);
            face=col;if offset(k)>0,face='w';end
            h(k)=plot(ax,t.load_fraction,t.psi_full,fmt{k},'Color',col,'LineWidth',1.03,...
                'MarkerSize',3.6,'MarkerIndices',k:4:21,'MarkerFaceColor',face);
        end
        lg=legend(ax,h,label,'Orientation','horizontal','NumColumns',2,'Box','off','FontSize',8.7,...
            'FontName',style.font,'Interpreter','none');
        lg.ItemTokenSize=[16 7];lg.Units='points';lg.Position=[L+17 T+124 156 24];
    else
        xlim(ax,[.4795 .4955]);xticks(ax,.480:.005:.495);xtickformat(ax,'%.3f');xtickangle(ax,0);
        if j==3
            ylim(ax,[.986 1.014]);yticks(ax,.990:.005:1.010);
        else
            ylim(ax,[.98 1.042]);yticks(ax,.98:.01:1.04);
        end
        ytickformat(ax,'%.3f');
        plot(ax,ax.XLim,[1 1],'--','Color',ref,'LineWidth',.85);
        fmt={'-o','--s',':^'};ms=[2.8 3.0 3.7];h=gobjects(1,3);
        for k=1:3
            t=sortrows(R(R.elements==sizes(k) & R.path_id==paths(j-2),:),'load_fraction');
            audit_series(t,[480 484:490 495]'/1000,ax);
            col=meshColor(k,:);face='w';if k==1,face=col;end
            h(k)=plot(ax,t.load_fraction,t.psi_full,fmt{k},'Color',col,'LineWidth',1.05,...
                'MarkerSize',ms(k),'MarkerFaceColor',face);
        end
        lg=legend(ax,h,{'40 elements','80 elements','160 elements'},'Orientation','horizontal',...
            'Box','off','FontSize',8.5,'FontName',style.font);
        lg.ItemTokenSize=[14 7];lg.Units='points';lg.Position=[L-1 T+124 192 12];
    end
    xlabel(ax,'Load ratio, \itH\rm / \itH\rm_{ref}','FontSize',10);
    ylabel(ax,['Shift ratio, ' char(936)],'FontSize',10,'Interpreter','none');
    text(ax,-.18,1.085,['(' char(96+j) ')'],'Units','normalized','FontWeight','bold',...
        'FontName',style.font,'FontSize',11,'Color',ink,'VerticalAlignment','middle');
end
drawnow
out=fullfile(folder,'Figure_S24');
set(f,'Visible','on');savefig(f,[out '.fig']);set(f,'Visible','off');
export_vector_pdf(f,[out '.pdf']);
print(f,[out '.emf'],'-dmeta','-painters');
print(f,[out '.svg'],'-dsvg','-painters');
close(f)
end

function audit_series(t,x,ax)
assert(height(t)==numel(x) && all(abs(t.load_fraction-x)<1e-12));
assert(all(t.psi_full>ax.YLim(1) & t.psi_full<ax.YLim(2)));
assert(all(abs(t.psi_full-(1-t.d_B_Nm./t.d_A_Nm))<1e-10));
assert(all(t.flip==(t.psi_full>1)) && nnz(diff(t.flip))==1);
end
