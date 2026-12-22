function panel_polish(f,id)
id=string(id);
lay=findall(f,'Type','tiledlayout');
set(lay,'TileSpacing','compact','Padding','compact');
for prev=reshape(findall(f,'Type','legend'),1,[])
 if any(string(prev.Layout.Tile)==["north","south","east","west"]),delete(prev);end
end
A=findall(f,'Type','axes');
for i=1:numel(A)
 a=A(i);
 labels=findall(a,'Type','text');tags=gobjects(0);
 for h=reshape(labels,1,[])
  if (ischar(h.String)||isStringScalar(h.String)) && ~isempty(regexp(char(h.String),'^\([a-z]\)$','once')),tags(end+1)=h;end
 end
 if isempty(tags),continue;end
 letter=char(tags(1).String);j=double(letter(2))-96;
 if startsWith(id,"complete_")
  a.TickLength=[0 0];a.Box='on';a.LineWidth=.65;
  continue
 end
 a.Box='on';a.TickDir='in';a.TickLength=[.013 .018];a.LineWidth=.7;
 a.GridColor=[.89 .91 .93];a.GridAlpha=1;a.GridLineStyle='-';
 a.XMinorGrid='off';a.YMinorGrid='off';
 a.XColor=[.11 .15 .20];a.YColor=a.XColor;
 a.FontName='Times New Roman';a.FontSize=9;a.LabelFontSizeMultiplier=1.04;
 delete(tags);
 title(a,letter,'FontName','Times New Roman','FontSize',10.5,'FontWeight','bold','Color',[.09 .16 .25]);
 a.TitleHorizontalAlignment='left';
 t=findall(a,'Type','text');
 for v=reshape(t,1,[])
   if strcmp(v.Units,'normalized') && v.Position(2)>1 && strcmp(v.HorizontalAlignment,'right')
      v.Position(2)=1.017;v.FontSize=8.5;v.Color=[.16 .22 .30];
   end
 end
 if any(id==["reaction_profiles" "response_profiles"])
  a.YLim=[-.035 1.035];a.YTick=0:.2:1;
 end
 if id=="channel_updates" && j>=3,a.YLim=[-5 100];a.YTick=0:20:100;end
 if id=="physical_transfer"
  q=findall(a,'Type','text');
  for h=reshape(q,1,[])
   if strcmp(h.HorizontalAlignment,'right') && h.Position(2)>1,h.FontSize=8;end
  end
 end
 if id=="query_cost" || (id=="coverage_mesh" && j==1)
  lines=findall(a,'Type','line');
  for h=reshape(lines,1,[])
   if strcmp(h.Marker,'o'),h.MarkerSize=6.3;h.LineWidth=1.25;end
   if strcmp(h.Marker,'s'),h.MarkerSize=3.6;h.LineWidth=1.1;end
   if strcmp(h.Marker,'^'),h.MarkerSize=4.9;h.LineWidth=1.05;end
  end
 end
 if any(id==["query_cost" "coverage_mesh"]) && (id=="query_cost" || j==1),a.XLim=[-1.35 49.35];end
 if id=="capacity_certificate" && j==1
  a.YLim=[0 1.88];a.XLim=[0 .103];
 end
 if ismember(id,["load_output_discrepancy","finite_step_remainder"])
  series=findall(a,'Type','line');
  labels=string({series.DisplayName});
  ids=startsWith(labels,'H/H_');
  curves=flipud(series(ids));assert(numel(curves)==3);
  if id=="finite_step_remainder"
   ref=series(~ids);assert(isscalar(ref));
   ref.DisplayName='Quadratic scaling';ref.HandleVisibility='on';ref.LineWidth=.9;ref.Color=[.42 .46 .50];
   curves=[curves;ref];
  end
  legend(a,curves);
 elseif id=="screening_evidence" && j==4
  series=flipud(findall(a,'Type','scatter'));assert(numel(series)==4);
  shown=arrayfun(@(h)any(h.XData>=.5 & h.XData<=1.5 & h.YData>=.5 & h.YData<=1.5),series);
  keys={'N1','N2','N3','N4'};
  legend(a,series(shown),keys(shown),'Location','northwest','NumColumns',2);
 elseif id=="physical_screening" && j==4
  series=findall(a,'Type','scatter');
  frozen=series(arrayfun(@(h)any(strcmp(h.Marker,{'square','s'})),series));
  updated=series(arrayfun(@(h)any(strcmp(h.Marker,{'o','circle'})),series));
  assert(isscalar(frozen) && isscalar(updated));
  series=[frozen;updated];
  legend(a,series,{'M0','M1'},'Orientation','vertical','Location','northwest');
 elseif id=="interaction_orders" && j<=2
  series=flipud(findall(a,'Type','scatter'));assert(numel(series)==4);
  for g=1:4
   assert(abs(mean(series(g).XData)-g)<1e-6);series(g).HandleVisibility='on';
  end
  leg=legend(a,series,{'First order','Second order','Third order','Fourth order'},'Orientation','horizontal');

 elseif id=="model_domain" && j==1
  patchKey=findall(a,'Type','patch');
  legend(a,patchKey,{'Calibration domain'},'Location','northwest');
 elseif id=="observation_consistency" && j==2
  series=flipud(findall(a,'Type','scatter'));
  legend(a,series(1:2),{'Test 1','Other tests'},'Location','northeast');
 elseif id=="supporting_physical_transfer" && j<3
  series=flipud(findall(a,'Type','scatter'));
  lines=flipud(findall(a,'Type','line'));
  flagged=series(arrayfun(@(h)strcmp(h.Marker,'x') && ~isempty(h.XData),series));
  obs=series(arrayfun(@(h)~strcmp(h.Marker,'x'),series));
  if ~isempty(flagged)
   for mark=reshape(flagged,1,[])
    target=lines(arrayfun(@(h)isequal(h.Color,mark.CData),lines));assert(isscalar(target));
    mark.DisplayName=[strtok(target.DisplayName) '  |v_0| > 0.1D'];mark.HandleVisibility='on';
   end
   legend(a,[lines(1);obs(1);lines(2);obs(2);flagged(:)],'Location','northwest');
  end
 elseif id=="supporting_physical_transfer" && j==3
  items=flipud(findall(a,'Type','bar'));
  assert(isequal([items.XData],[1 2 3 4 7]));
  legend(a,items,{'T7','T5','T1','T4','T6'},'Location','northeast','NumColumns',2);
  text(a,.96,.65,'NA = inadmissible','Units','normalized','Color',[.18 .22 .30],'HorizontalAlignment','right','FontName','Times New Roman','FontSize',8.5);
 elseif id=="supporting_physical_transfer" && j==4
  area=findall(a,'Type','patch');area.HandleVisibility='on';
  series=flipud(findall(a,'Type','scatter'));
  misses=series(arrayfun(@(h)strcmp(h.Marker,'x'),series));
  assert(numel(misses)==2);
  legend(a,[area;misses(:)],{'Calibration domain','T2 inadmissible','T3 inadmissible'},'Location','northeast');
 elseif id=="numerical_verification" && j>=3
  if j==3,legend(a,findall(a,'Type','line'),{'Max. over outputs'},'Location','southwest');
  else,legend(a,findall(a,'Type','line'),{'Module error'},'Location','northwest');end

 end
 lg=a.Legend;
 named=["physical_transfer","independent_bending","transfer_error_structure","predictive_accuracy",...
  "source_transmission","reaction_profiles","response_profiles","equilibrium_balance","moving_peak","approximation_cost"];
 if any(id==named) && ~(id=="approximation_cost" && j==3)
  if isempty(lg) || ~isvalid(lg)
   lg=legend(a,'show');
  end
 end
 if id=="reaction_interactions"
  if j<=2
   lg=legend(a,flipud(findall(a,'Type','bar')),{'p update','Other updates','Interaction'});
  else
   lg=legend(a,'show');
  end
 elseif id=="residual_output_error"
  obj=flipud(findall(a,'Type','scatter'));set(obj,'HandleVisibility','on');
  lg=legend(a,obj,{'Clay','Sand 55%','Sand 85%'});
 elseif id=="path_integral"
  if j<3,lg=legend(a,'show');else
   lg=legend(a,[findall(a,'Type','scatter');findall(a,'Type','line')],{'Path integral','Equality'});
  end
 elseif id=="approximation_cost" && j==3
  lg=legend(a,flipud(findall(a,'Type','scatter')),{'FRC1','FRC2','Full Newton'});
 elseif id=="query_cost"
  lines=flipud(findall(a,'Type','line'));base=findall(a,'Type','constantline');
  assert(numel(lines)==3 && isscalar(base));
  lg=legend(a,[lines(2);lines(3);lines(1);base],{'Correction risk','Margin','Random mean','Solve all'});
 elseif (id=="physical_tradeoffs" && j~=3) || (id=="physical_screening" && j<4)
  bars=flipud(findall(a,'Type','bar'));
  if ~strcmp(bars(1).LineStyle,'--'),bars=flipud(bars);end
  assert(numel(bars)==2 && strcmp(bars(1).LineStyle,'--'));
  lg=legend(a,bars,{'M0','M1'});
 elseif id=="numerical_verification" && j==2
  lg=legend(a,flipud(findall(a,'Type','line')),{'v_0','\theta_0','M(0.37L)','M_{max}'});
 elseif id=="numerical_verification" && j==1
  rule=findall(a,'Type','constantline');rule.HandleVisibility='on';
  lg=legend(a,[findall(a,'Type','line');rule],{'Relative difference','Tolerance'});
 end
 if id=="model_domain" && j==4
  lg=legend(a,{'All geometries'},'Location','northwest');
 end
 if isempty(lg)||~isvalid(lg),continue;end
 lg.AutoUpdate='off';lg.FontName='Times New Roman';lg.FontSize=8.5;lg.Box='off';lg.TextColor=[.09 .15 .21];
 nc=1;w=16;loc='northwest';
 switch id
  case {"load_output_discrepancy","finite_step_remainder"}
   w=13;
   if id=="finite_step_remainder",loc='northoutside';nc=2;lg.String={'H/H_{ref} = 0.1','H/H_{ref} = 0.5','H/H_{ref} = 1','Quadratic'};end
  case "predictive_accuracy"
   if j==4,loc='southeast';w=12;end
  case "source_transmission"
   if j>2,loc='southwest';end
  case "channel_updates"
   nc=4;w=14;
   loc='north';if j<3,a.YLim=[-110 145];a.YTick=-100:50:100;end
  case "interaction_orders"
   if j<=2,loc='northeast';nc=2;w=11;
   elseif j==3,loc='southeast';else,w=12;end
  case {"reaction_profiles","response_profiles"}
   w=12;lg.String={'M0','Midpoint','M1'};
   if j>3,loc='southeast';end
   if j==4 && id=="reaction_profiles",loc='southwest';end
   if j<4 && id=="response_profiles",loc='southwest';end
  case "physical_transfer"
   pos={'southeast','east','southeast','southeast','southeast','southeast'};
   loc=pos{j};w=13;
  case "transfer_error_structure"
   w=12;nc=2;
   if j<=2,loc='northeast';end
  case "independent_bending"
   loc='west';w=13;
  case "screening_evidence"
   if j==1,loc='northeast';elseif j==2,loc='north';a.YLim=[0 60];nc=3;else,nc=2;end
   w=13;
  case "capacity_certificate"
   if j==2,loc='northeast';end
  case "physical_screening"
   lg.String={'M0 frozen','M1 updated'};
   if j==1,loc='northeast';elseif j==3,loc='north';a.YLim=[0 11];nc=2;end
   w=13;
  case "numerical_verification"
   if j==1,loc='northeast';elseif j==2,loc='northeast';nc=2;elseif j==3,loc='southwest';w=12;end
  case "path_integral"
   w=12;
  case "observation_consistency"
   pos={'northwest','northeast','northwest','southeast'};loc=pos{j};
  case "calibration_sensitivity"
   pos={'northeast','northeast','east','northoutside'};loc=pos{j};
   if j==3,nc=3;elseif j==4,nc=2;end
  case "sensor_consistency"
   loc='southeast';w=11;nc=1;
  case "model_domain"
   if j==2,nc=3;elseif j==4,loc='north';a.YLim=[0 1.3];end
  case "reaction_interactions"
   if j<=2,loc='north';nc=3;w=13;lims=a.YLim;a.YLim=[lims(1) lims(2)+.24*diff(lims)];elseif j==4,loc='southeast';end
  case "equilibrium_balance"
   if j<=3,loc='west';w=14;
   elseif j==4,loc='northoutside';nc=2;w=12;
   else,loc='west';w=14;end
  case "moving_peak"
   pos={'northeast','northoutside','northoutside','southeast'};loc=pos{j};
   if j==2,nc=3;elseif j==3,nc=2;end
  case "approximation_cost"
   if j~=3,loc='southeast';end
  case "residual_output_error"
   loc='northwest';nc=1;w=11;
  case "supporting_physical_transfer"
   if j<=2,w=10;if j==2,a.XLim=[-.8 8.4];end;else,w=12;loc='northeast';if j==3,nc=2;end;end
  case "transfer_sensitivity"
   pos={'northeast','northwest','northeast','southeast'};loc=pos{j};w=12;
  case "transfer_challenges"
   loc='northwest';
  case "query_cost"
   if j==1,loc='northoutside';nc=2;end
  case "coverage_mesh"
   if j==1,loc='northoutside';nc=3;elseif j<=3,loc='northwest';nc=2;w=11;else,loc='northoutside';nc=2;end
  case "physical_tradeoffs"
   loc='north';nc=2;w=14;
   if j~=3,lg.String={'M0 frozen','M1 updated'};end
   if j==1,a.YLim=[0 16];elseif j==3,a.YLim=[0 69];end
 end
 rule=findall(a,'Type','constantline');
 guide=findall(a,'Type','line','LineStyle',':');
 extra=gobjects(0);labels={};
 switch id
  case "predictive_accuracy"
   if j<4
    extra=rule(1);labels={'1% and 5%'};
   else
    lg.String={'Displacement','Rotation','Outside range'};
    extra=[guide;rule];labels={'Equality','1% error'};
   end
  case "interaction_orders"
   if j==4
    lg.String={'S1  Clay','S2  Sand 55%','S3  Sand 85%'};
    extra=guide;labels={'No cancellation'};
   end
  case "transfer_error_structure"
   connectors=findall(a,'Type','line','LineStyle','-','Marker','none');
   extra=connectors(1);labels={'Paired errors'};
   if j<=2
    extra=[extra;rule];labels=[labels {'10% criterion'}];
   end
   loc='north';nc=3;a.YLim=[0 58];a.YTick=0:10:50;
   if j<3,nc=2;end
  case "independent_bending"
   extra=rule;labels={'Mudline'};
  case {"screening_evidence","physical_screening"}
   if (id=="screening_evidence" && j>=3) || j==4
    extra=[findall(a,'Type','line','LineStyle','--');rule(1)];
    labels={'Equality','Limit at 1'};
    if j==4,nc=1;end
   end
  case "capacity_certificate"
   if j==1
    lg.String={'Clay','Sand 55%','Sand 85%'};
    extra=rule;labels={'Moment bound'};
   end
  case "observation_consistency"
   if j==1,extra=guide;labels={'Moment balance'};
   elseif j==2,extra=rule;labels={'Moment balance'};
   elseif j==4,extra=rule;labels={'Last raw sample'};end
  case "approximation_cost"
   if j<3,extra=rule;labels={'Equal time'};w=10;
   elseif j==4
    vert=rule(arrayfun(@(r)strcmp(r.InterceptAxis,'x'),rule));
    horiz=rule(arrayfun(@(r)strcmp(r.InterceptAxis,'y'),rule));
    vert.LineStyle='--';extra=[vert;horiz];labels={'Equal time','1% error'};
   end
  case "transfer_sensitivity"
   if j==2,extra=guide;labels={'Equality'};
   elseif j==3,extra=rule;labels={'10% criterion'};end
  case "transfer_challenges"
   if j==1,extra=rule;labels={'10% criterion'};end
  case "query_cost"
   extra=findall(a,'Type','patch');labels={'Random range'};
   if j==1,nc=2;end
  case "coverage_mesh"
   if j==2 || j==3
    loc='southeast';a.YLim=[1e-6 1];a.YTick=10.^(-6:2:0);
   elseif j==1
    lg.String={'Correction risk','Margin','Random mean'};
    extra=[findall(a,'Type','patch');rule];labels={'Random range','38 references'};nc=2;
   end
 end
 if ~isempty(labels)
  assert(numel(extra)==numel(labels),char(id+" auxiliary labels "+string(j)));
  children=lg.PlotChildren(:);
  names=lg.String(:);
  [matched,where]=ismember(string(names),arrayfun(@(c)string(c.DisplayName),children));
  assert(all(matched) && numel(unique(where))==numel(names),char(id+" legend links "+string(j)));
  children=children(where);
  set(extra,'HandleVisibility','on');
  if ~isempty(rule),set(rule,'Color',[.36 .40 .45],'LineWidth',.85);end
  for v=reshape(extra,1,[])
   if strcmp(v.Type,'line') && strcmp(v.LineStyle,':'),v.Color=[.36 .40 .45];v.LineWidth=.85;end
  end
  lg=legend(a,[children(:);extra(:)],[names;labels(:)]);
  lg.AutoUpdate='off';lg.FontName='Times New Roman';lg.FontSize=8.5;lg.Box='off';lg.TextColor=[.09 .15 .21];
 end

 lg.Orientation='horizontal';lg.NumColumns=nc;lg.ItemTokenSize=[w 10];lg.Location=loc;
end
drawnow
end
