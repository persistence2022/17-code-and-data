function Figure_05(data,folder)
if nargin<2,folder=pwd;end
C=readtable(fullfile(data,'Computation','Coupling','cases.csv'),'TextType','string');
F=readtable(fullfile(data,'Computation','Coupling','sand_extension.csv'),'TextType','string');
E=readtable(fullfile(data,'Additional_Analyses','factorial.csv'),'TextType','string');
R=readtable(fullfile(data,'Additional_Analyses','threshold.csv'),'TextType','string');
R=R(R.elements==40 & R.levels==10 & abs(R.tolerance-1e-7)<1e-14 & R.peak=="gauss",:);
paths=["S2_G3_H2_D1" "S3_G2_H2_D1"];
D=sortrows(C(C.soil>1,:),{'load','soil','geometry','delta'});
[ok,idx]=ismember(D.path,F.path_id);assert(all(ok));F=F(idx,:);
E=sortrows(E,{'load_fraction','L_m','h_m','wall','D_actual_m'});
f=figure('Visible','off','Units','points','Position',[40 40 510 540],'Color','w','Renderer','painters');
set(f,'PaperUnits','points','PaperSize',[510 540],'PaperPosition',[0 0 510 540],'PaperPositionMode','manual');
ink=[.10 .18 .28];aColor=[.92 .41 .14];bColor=[.22 .44 .66];soil=[140 107 177;208 139 40;50 166 160]/255;ms={'o','s','^'};
scale=363/540;
for j=1:6
    L=.105+.485*mod(j-1,2);T=(.124+.49*(2-floor((j-1)/2)))*scale;
    ax=axes(f,'Position',[L T .373 .314*scale],'FontName','Times New Roman','FontSize',9.2,'Box','on','LineWidth',.72,'XColor',ink,'YColor',ink,'TickDir','out','TickLength',[.019 .019],'Layer','top');
    hold(ax,'on'); ax.YGrid='on';ax.GridAlpha=.18;
    if j==1||j==2
        if j==1
            a=D.A_M_m_pct-D.A_M_p_pct;b=D.B_M_m_pct-D.B_M_p_pct;groups=3;n=12;tl={'0.1','0.5','1.0'};
        else
            a=E.gauss_A_m_pct-E.gauss_A_p_pct;b=E.gauss_B_m_pct-E.gauss_B_p_pct;groups=2;n=16;tl={'0.25','0.85'};
        end
        x=1:numel(a);
        plot(ax,[x;x],[a';b'],'-','Color',[.69 .74 .78],'LineWidth',.73);
        for k=1:groups-1,xline(ax,k*n+.5,':','Color',[.50 .54 .61]);end
        yline(ax,0,'--','Color',ink,'LineWidth',.85);
        l1=plot(ax,x,a,'o','MarkerSize',3.5,'Color',aColor,'MarkerFaceColor',aColor);
        l2=plot(ax,x,b,'s','MarkerSize',3.6,'Color',bColor,'LineWidth',.88,'MarkerFaceColor','w');
        xlim(ax,[0 length(x)+1]);ylim(ax,[-45 105]);yticks(ax,[-40 -20 0 20 40 60 80 100]);xticks(ax,(.5+(0:groups-1)+0)*n+.5);xticklabels(ax,tl);
        ylabel(ax,'Share gap, \itm\rm - \itp\rm (pp)','FontSize',10);
        xlabel(ax,'Load ratio, \itH\rm / \itH\rm_{ref}','FontSize',10);
        lg=legend(ax,[l1,l2],{'A   Whole law','B   Shared \itp'},'Orientation','horizontal','Box','off','FontSize',8.8);
        lg.ItemTokenSize=[12 7];lg.Units='normalized';lg.Position=[L+.036 T+.32*scale .31 .05*scale];
    elseif j==3
        x=1:36;
        for k=1:2,xline(ax,k*12+.5,':','Color',[.50 .54 .61]);end
        for k=2:3
            sel=D.soil==k;
            h(k-1)=plot(ax,x(sel),F.M_p_in_m(sel),ms{k},'MarkerSize',4.2,'Color',soil(k,:),'LineWidth',.9,'MarkerFaceColor','w');
        end
        xlim(ax,[0 37]);ylim(ax,[15 40]);xticks(ax,[6.5 18.5 30.5]);xticklabels(ax,{'0.1','0.5','1.0'});
        xlabel(ax,'Load ratio, \itH\rm / \itH\rm_{ref}','FontSize',10);ylabel(ax,'Internal \itp\rm share (%)','FontSize',10);
        lg=legend(ax,h,{'Sand 55%','Sand 85%'},'Orientation','horizontal','Box','off','FontSize',8.8);
        lg.ItemTokenSize=[12 7];lg.Units='normalized';lg.Position=[L+.04 T+.32*scale .30 .05*scale];
    elseif j==4
        for k=1:3
            sel=C.soil==k;h(k)=plot(ax,C.v_frozen_error_pct(sel),C.M_frozen_error_pct(sel),ms{k},'MarkerSize',4.3,'Color',soil(k,:),'LineWidth',.95,'MarkerFaceColor','w');
        end
        set(ax,'XScale','log'); xlim(ax,[3 75]);ylim(ax,[0 .70]);yticks(ax,0:.2:.6);xticks(ax,[4 8 16 32 64]);xticklabels(ax,{'4','8','16','32','64'});
        xlabel(ax,'Displacement error (%)','FontSize',10);ylabel(ax,'Peak moment error (%)','FontSize',10);
        lg=legend(ax,h,{'Clay','Sand 55%','Sand 85%'},'Orientation','horizontal','Box','off','FontSize',8.8);
        lg.ItemTokenSize=[11 7];lg.Units='normalized';lg.Position=[L+.016 T+.32*scale .355 .05*scale];
    else
        pick=R.path_id==paths(j-4) & R.load_fraction>=.484 & R.load_fraction<=.490;
        r=sortrows(R(pick,:),'load_fraction');
        x=r.load_fraction;
        assert(numel(x)==7 && all(abs(x-(484:490)'/1000)<1e-12));
        ax.Layer='bottom';
        plot(ax,[.4835 .4905],[1 1],'--','Color',[.38 .44 .52],'LineWidth',.85);
        l1=plot(ax,x,r.psi_full,'-o','Color',ink,'LineWidth',1.05,'MarkerSize',3.15,'MarkerFaceColor',ink);
        l2=plot(ax,x,r.psi_singleton,'--s','Color',aColor,'LineWidth',1.00,'MarkerSize',4.0,'MarkerFaceColor','w');
        l3=plot(ax,x,r.psi_two,':d','Color',[.02 .48 .47],'LineWidth',1.05,'MarkerSize',3.9,'MarkerFaceColor','w');
        xlim(ax,[.4835 .4905]);xticks(ax,x);xtickformat(ax,'%.3f');xtickangle(ax,0);
        if j==5
            ylim(ax,[.993 1.029]);yticks(ax,.995:.005:1.025);
        else
            ylim(ax,[.982 1.018]);yticks(ax,.985:.005:1.015);
        end
        ratios=[r.psi_full r.psi_singleton r.psi_two];
        assert(all(ratios>ax.YLim(1) & ratios<ax.YLim(2),'all'));
        ytickformat(ax,'%.3f');
        xlabel(ax,'Load ratio, \itH\rm / \itH\rm_{ref}','FontSize',10);
        ylabel(ax,['Shift ratio, ' char(936)],'FontSize',10,'Interpreter','none');
        lg=legend(ax,[l1 l2 l3],{'Eight states','One state','Two states'},'Orientation','horizontal','Box','off','FontSize',8.8);
        lg.ItemTokenSize=[16 7];lg.Units='normalized';lg.Position=[L T+.32*scale .373 .05*scale];
    end
    text(ax,-.18,1.075,['(' char(96+j) ')'],'Units','normalized','FontWeight','bold','FontName','Times New Roman','FontSize',11,'Color',ink,'VerticalAlignment','middle');
end
drawnow
out=fullfile(folder,'Figure_05');
set(f,'Visible','on');savefig(f,[out '.fig']);set(f,'Visible','off');
addpath(fullfile(data,'Computation','plotting'));export_vector_pdf(f,[out '.pdf']);
print(f,[out '.emf'],'-dmeta','-painters');
print(f,[out '.svg'],'-dsvg','-painters');
close(f)
end
