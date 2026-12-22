function moment_detail(f)
axesList=findall(f,'Type','axes');
for k=1:numel(axesList)
 if axesList(k).Layout.Tile==4,a=axesList(k);break;end
end
lines=findobj(a,'Type','line');a.Units='normalized';pos=a.Position;
r=[pos(1)+.30*pos(3),pos(2)+.335*pos(4),.61*pos(3),.29*pos(4)];
b=axes('Parent',f,'Units','normalized','Position',r,'Box','on','Color','w','Tag','MomentDetail','FontName','Times New Roman','FontSize',7.8,'LineWidth',.6,'XLim',[-.05 1.05],'YLim',[1.4 3.6],'XTick',[0 1],'YTick',[2 3],'TickDir','in');
hold(b,'on');
for j=1:numel(lines)
 p=lines(j);
 if min(p.YData)>1.4 && max(p.YData)<3.6
  h=copyobj(p,b);h.MarkerSize=3.2;h.LineWidth=1;h.HandleVisibility='off';
 end
end
assert(numel(findall(b,'Type','line'))==2);
end
