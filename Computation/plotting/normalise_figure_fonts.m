function changes=normalise_figure_fonts(f)

changes=struct('class',{},'property',{},'before',{},'after',{});
objects=findall(f);
properties={'String','XTickLabel','YTickLabel','ZTickLabel'};
for k=1:numel(objects)
 h=objects(k);
 if isprop(h,'FontName') && ~strcmp(h.FontName,'Times New Roman')
  changes(end+1)=struct('class',class(h),'property','FontName','before',h.FontName,'after','Times New Roman');
  h.FontName='Times New Roman';
 end
 for j=1:numel(properties)
  p=properties{j};if ~isprop(h,p),continue;end
  a=h.(p);b=replace_symbols(a);
  if ~isequal(a,b)
   changes(end+1)=struct('class',class(h),'property',p,'before',{a},'after',{b});
   h.(p)=b;
  end
 end
end
end

function b=replace_symbols(a)
b=a;
if ~(ischar(a)||isstring(a)||iscellstr(a)),return;end
names={'\Delta','\theta','\nu','\kappa'};
glyphs={'Δ','{\it θ}','{\it ν}','{\it κ}'};
for j=1:numel(names),b=strrep(b,names{j},glyphs{j});end
end
