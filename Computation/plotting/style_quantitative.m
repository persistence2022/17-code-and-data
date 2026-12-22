function style_quantitative(f,id)
key=string(id);
f.Name='';
f.NumberTitle='off';
f.Color='w';
f.InvertHardcopy='off';
f.Renderer='painters';
f.Units='centimeters';
sz=f.Position(3:4);
set(f,'PaperUnits','centimeters','PaperSize',sz,'PaperPosition',[0 0 sz],'PaperPositionMode','manual');
ax=findall(f,'Type','axes');
for i=1:numel(ax)
 a=ax(i);
 panel=char(join(string(a.Title.String)));
 if ~isempty(panel)
  a.TitleHorizontalAlignment='left';
  a.Title.FontName='Times New Roman';
  a.Title.FontWeight='bold';
  a.Title.FontSize=11;
 end
 for t=reshape(findall(a,'Type','text'),1,[])
  if any(t==[a.Title,a.XLabel,a.YLabel,a.ZLabel]) || isempty(t.String),continue;end
  str=string(t.String);
  if strcmp(t.Units,'normalized') && t.Position(2)>1
   if ~isempty(regexp(char(str),'^\([a-z]\)$','once'))
    t.FontName='Times New Roman';t.FontWeight='bold';t.FontSize=11;
   else
    delete(t);
   end
  elseif any(key==["load_output_discrepancy","finite_step_remainder"]) && strcmp(t.Units,'data') && t.Position(1)>10.01 && any(str==["0.1","0.5","1"])
   delete(t);
  elseif str=="Model M1 unavailable"
   t.String='Update unavailable';
   t.Position(1:2)=[.948 .237];
  end
 end
 if key=="load_output_discrepancy"
  for h=reshape(findall(a,'Type','line'),1,[])
   if numel(h.XData)==2 && min(h.XData)>10 && strcmp(h.HandleVisibility,'off'),delete(h);end
  end
  a.XLim=[-11 11];a.XTick=-10:5:10;
 elseif key=="finite_step_remainder"
  a.XLim=[2.25 11.15];a.XTick=[2.5 5 10];a.XTickLabel={'2.5','5','10'};
 elseif key=="screening_evidence" && strcmp(panel,'(d)')
  a.YLabel.String='Frozen utilisation';
 elseif key=="physical_tradeoffs" && strcmp(panel,'(c)')
  a.XTickLabel={'Frozen','Updated'};
 end
 g=a.Legend;
 if isempty(g),continue;end
 g.FontName='Times New Roman';g.FontSize=8.5;g.Box='off';
 g.ItemTokenSize=[13 10];
 g.AutoUpdate='off';
 names=string(g.String);
 names(ismember(names,["M0","M0 frozen"]))="Frozen";
 names(ismember(names,["M1","M1 updated"]))="Updated";
 g.String=cellstr(names);
 if key=="physical_transfer" && strcmp(panel,'(b)')
  g.Location='southeast';
 elseif key=="reaction_profiles" && any(strcmp(panel,{'(e)','(f)'}))
  a.XLim(2)=.190*abs(a.XLim(1));g.ItemTokenSize=[11 10];
 elseif key=="finite_step_remainder"
  yl=a.YLim; a.YLim=[yl(1)*.52,yl(2)*(yl(2)/yl(1))^.27];g.Location='north';g.ItemTokenSize=[10 10];g.String={'H/H_{ref}=0.1','H/H_{ref}=0.5','H/H_{ref}=1','Quadratic'};
 elseif key=="equilibrium_balance" && any(strcmp(panel,{'(d)','(e)','(f)'}))
  g.Location='north';g.NumColumns=4;g.ItemTokenSize=[10 10];g.String={'p','m','H_b','M_b'};
  a.YLim(2)=max(116,a.YLim(2));
 elseif key=="coverage_mesh" && strcmp(panel,'(d)')
  g.Location='north'; a.YLim(2)=max(74,a.YLim(2));a.YTick=0:10:70;
 elseif key=="coverage_mesh" && strcmp(panel,'(a)')
  g.Location='north';g.NumColumns=2;g.ItemTokenSize=[13 10];a.YLim=[35.55 39.52];a.YTick=36:39;
 elseif key=="query_cost" && strcmp(panel,'(a)')
  g.Location='north';g.NumColumns=2;g.ItemTokenSize=[13 10];a.YLim=[6.20 13.00];a.YTick=7:12;
 elseif key=="moving_peak" && any(strcmp(panel,{'(b)','(c)'}))
  g.Location='north'; low=a.YLim(1);high=a.YLim(2);a.YLim=[low*.42 high*32];
 elseif key=="calibration_sensitivity" && strcmp(panel,'(d)')
  g.Location='north';a.YLim(2)=max(88,a.YLim(2));
 elseif key=="calibration_sensitivity" && any(strcmp(panel,{'(a)','(b)'}))
  g.String={'Grid','Refinement','Fixed fit'};
 elseif key=="capacity_certificate" && strcmp(panel,'(a)')
  a.XLim(1)=-.0035;a.YLim(1)=-.059;
 elseif key=="numerical_verification" && strcmp(panel,'(c)')
  a.YLim(1)=a.YLim(1)/7;
 elseif key=="residual_output_error" || (key=="approximation_cost" && strcmp(panel,'(d)'))
  a.YLim=[a.YLim(1)/1.48 a.YLim(2)*1.48];
 elseif key=="reaction_interactions" && any(strcmp(panel,{'(c)','(d)'}))
  a.YLim=a.YLim+[-.65 .65];
 end
end
drawnow;
if key=="equilibrium_balance"
 inset=findobj(ax,'Tag','MomentDetail');
 for i=1:numel(ax)
  if strcmp(ax(i).Title.String,'(d)')
   pos=ax(i).Position;
   if ~isempty(inset)
    inset.Units='normalized';
    inset.Position=[pos(1)+.28*pos(3),pos(2)+.325*pos(4),.61*pos(3),.267*pos(4)];
   end
  end
 end
end
drawnow;
end


