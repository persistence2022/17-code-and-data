function Figure_S25(data,folder)
if nargin<2,folder=pwd;end
previous=path;
restore=onCleanup(@()path(previous));
addpath(fullfile(data,'Computation','plotting'));
style=figure_style();
base=fullfile(data,'Additional_Analyses');
S=readtable(fullfile(base,'diameter_states.csv'),'TextType','string');
R=readtable(fullfile(base,'diameter_ranking.csv'),'TextType','string');
groups=[3.7 8 -.05;3.7 8 .05;4.6 10 -.05;4.6 10 .05];
density=[.60 .80];
B=brackets(S,R,groups,density);
W=510;H=216;
f=figure('Visible','off','Units','points','Position',[40 40 W H],'Color','w','Renderer','painters');
set(f,'PaperUnits','points','PaperSize',[W H],'PaperPosition',[0 0 W H],'PaperPositionMode','manual');
ink=[.10 .18 .28];
rule=[.78 .82 .86];
markers={'s','^'};
axisTitle={'Load ratio, \itH\rm / \itH\rm_{ref}','Horizontal force, \itH\rm (MN)'};
scale=[.47 .78;18.8 35.8];
ticks={.50:.05:.75,20:2:34};
format={'%.3f','%.2f'};
position=[102 309];span=189;bottom=40;rise=148;
for j=1:2
    L=position(j);
    ax=axes(f,'Units','points','Position',[L bottom span rise],'FontName',style.font,...
        'FontSize',9.2,'Box','on','LineWidth',.72,'XColor',ink,'YColor',ink,...
        'TickDir','out','TickLength',[.019 .019],'Layer','bottom');
    hold(ax,'on');
    xlim(ax,scale(j,:));xticks(ax,ticks{j});xtickangle(ax,0);
    if j==1,xtickformat(ax,'%.2f');end
    ylim(ax,[.5 4.5]);yticks(ax,[]);
    for k=1:3
        plot(ax,ax.XLim,[k k]+.5,'Color',rule,'LineWidth',.52);
    end
    h=gobjects(1,2);
    for k=1:4
        y=5-k;
        for i=1:2
            x=reshape(B(k,i,:,j),1,2);
            v=y+.20*(3-2*i);
            col=style.soilColors(1+i,:);
            h(i)=plot(ax,x,[v v],'-','Color',col,'LineWidth',1.35,'Marker',markers{i},...
                'MarkerSize',4.2,'MarkerFaceColor',col);
            offset=6.8*diff(ax.XLim)/span;
            if i==j
                anchor=x(1)-offset;side='right';
            else
                anchor=x(2)+offset;side='left';
            end
            range=[sprintf(format{j},x(1)) char(8211) sprintf(format{j},x(2))];
            text(ax,anchor,v,range,'HorizontalAlignment',side,'VerticalAlignment','middle',...
                'FontName',style.font,'FontSize',9,'Color',ink,'Interpreter','none');
        end
    end
    xlabel(ax,axisTitle{j},'FontSize',10);
    text(ax,0,1.10,['(' char(96+j) ')'],'Units','normalized','FontWeight','bold',...
        'FontName',style.font,'FontSize',11,'Color',ink,'VerticalAlignment','middle');
    lg=legend(ax,h,{'\itD\rm_r = 60%','\itD\rm_r = 80%'},'Orientation','horizontal',...
        'Box','off','FontSize',9.4,'FontName',style.font,'TextColor',ink);
    lg.ItemTokenSize=[16 7];lg.AutoUpdate='off';lg.Units='points';lg.Position=[L+22 bottom+rise+8 155 13];
    if j==1
        xcol=([18 48 78]-L)/span;
        header={'\itL\rm/\itD\rm_0','\ith\rm/\itD\rm_0',['\it' char(948)]};
        for c=1:3
            rowtext(ax,xcol(c),1.10,header{c},10,ink,style.font);
        end
        for k=1:4
            step=sprintf('%+d%%',round(groups(k,3)*100));
            items={num2str(groups(k,1)),num2str(groups(k,2)),strrep(step,'-',char(8722))};
            for c=1:3
                rowtext(ax,xcol(c),(4.5-k)/4,items{c},9.7,ink,style.font);
            end
        end
        for k=0:4
            colour=rule;weight=.52;
            if k==0 || k==4,colour=ink;weight=.72;end
            edge=scale(1,1)+([5 94]-L)*diff(ax.XLim)/span;
            plot(ax,edge,[k k]+.5,'Color',colour,'LineWidth',weight,'Clipping','off','HandleVisibility','off');
        end
    end
end
drawnow
out=fullfile(folder,'Figure_S25');
set(f,'Visible','on');savefig(f,[out '.fig']);set(f,'Visible','off');
export_vector_pdf(f,[out '.pdf']);
print(f,[out '.emf'],'-dmeta','-painters');
print(f,[out '.svg'],'-dsvg','-painters');
close(f)
end

function rowtext(ax,x,y,label,sz,ink,font)
text(ax,x,y,label,'Units','normalized','HorizontalAlignment','center','VerticalAlignment','middle',...
    'FontName',font,'FontSize',sz,'Color',ink);
end

function B=brackets(S,R,groups,density)
assert(height(S)==168 && numel(unique(S.path_id))==168 && height(R)==336);
assert(all(S.elements==40 & S.levels==40 & abs(S.tolerance-1e-8)<1e-14));
assert(all(S.max_final_residual<=S.tolerance & abs(S.H_N./S.H_ref_N-S.load_fraction)<1e-12));
assert(all(abs(S.D_actual_m./S.D0_m-1-S.diameter_step)<1e-12));
assert(all(abs(R.psi_full-(1-R.d_B_Nm./R.d_A_Nm))<1e-10));
assert(all(R.flip==(R.psi_full>1) & R.flip==(R.leader_A~=R.leader_B)));
peaks=["gauss" "element"];
B=zeros(4,2,2,2);
for k=1:4
    for i=1:2
        ix=abs(S.L_m./S.D0_m-groups(k,1))<1e-10 & abs(S.h_m./S.D0_m-groups(k,2))<1e-10 & ...
            abs(S.diameter_step-groups(k,3))<1e-10 & abs(S.Dr-density(i))<1e-10;
        t=sortrows(S(ix,:),'load_fraction');
        assert(height(t)==21 && all(abs(t.load_fraction-(12:32)'/40)<1e-12));
        assert(all(abs(t.H_ref_N./t.H_ref_N(1)-1)<1e-12));
        crossing=zeros(1,2);
        for q=1:2
            u=R(R.peak==peaks(q),:);
            [found,id]=ismember(t.path_id,u.path_id);
            assert(all(found) && height(u)==168);
            u=u(id,:);
            assert(all(u.elements==t.elements & u.levels==t.levels & u.tolerance==t.tolerance));
            assert(all(u.load_fraction==t.load_fraction & u.Dr==t.Dr & u.diameter_step==t.diameter_step));
            assert(all(u.L_m==t.L_m & u.h_m==t.h_m & u.D0_m==t.D0_m));
            assert(nnz(diff(u.flip))==1 && u.flip(1)==0 && u.flip(end)==1);
            crossing(q)=find(diff(u.flip)==1);
        end
        assert(crossing(1)==crossing(2));
        pair=crossing(1)+(0:1);
        B(k,i,:,1)=t.load_fraction(pair);
        B(k,i,:,2)=t.H_N(pair)/1e6;
    end
end
end
