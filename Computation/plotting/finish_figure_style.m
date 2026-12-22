function finish_figure_style(f)
ax=findall(f,'Type','axes');
for k=1:numel(ax)
 a=ax(k);
 if strcmp(a.XLimMode,'auto'),a.XLim=padded(a.XLim,a.XScale);end
 if strcmp(a.YLimMode,'auto'),a.YLim=padded(a.YLim,a.YScale);end
 a.XMinorGrid='off';a.YMinorGrid='off';
 a.GridColor=a.GridAlpha*a.GridColor+(1-a.GridAlpha)*[1 1 1];a.GridAlpha=1;
 a.MinorGridColor=a.MinorGridAlpha*a.MinorGridColor+(1-a.MinorGridAlpha)*[1 1 1];a.MinorGridAlpha=1;
end
refs=findall(f,'-isa','matlab.graphics.chart.decoration.ConstantLine');
for k=1:numel(refs)
 refs(k).Color=[.60 .60 .60];refs(k).Alpha=1;refs(k).Layer='bottom';
end
lg=findall(f,'Type','legend');
for k=1:numel(lg),lg(k).Box='off';lg(k).FontName='Times New Roman';lg(k).FontSize=8;end
drawnow;
for k=1:numel(ax)
 for name=["X","Y","Z"]
  ax(k).(name+"Lim")=ax(k).(name+"Lim");
  ax(k).(name+"Tick")=ax(k).(name+"Tick");
 end
end
end
function v=padded(v,scale)
if strcmp(scale,'log')
 if v(1)<=0||v(2)<=v(1),return;end
 v=10.^(log10(v)+[-1 1]*.035*diff(log10(v)));
else
 v=v+[-1 1]*.035*diff(v);
end
end
