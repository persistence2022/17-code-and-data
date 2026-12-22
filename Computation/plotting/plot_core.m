function plot_core(stageRoot)
if nargin<1,stageRoot=fileparts(fileparts(mfilename('fullpath')));end
src=fullfile(stageRoot,'results','core','formal');out=stageRoot;
if ~isfolder(out),mkdir(out);end
P=readtable(fullfile(src,'prediction_results.csv'),'TextType','string');
X=readtable(fullfile(src,'path_states.csv'),'TextType','string');
F=readtable(fullfile(src,'factorial_results.csv'),'TextType','string');
M=readtable(fullfile(src,'mechanism_diagnostics.csv'),'TextType','string');
C=readtable(fullfile(src,'cost_results.csv'),'TextType','string');
D=readtable(fullfile(src,'design_matrix.csv'),'TextType','string');
S=readtable(fullfile(src,'step_scaling.csv'),'TextType','string');
N=readtable(fullfile(stageRoot,'sensitivity','core','formal','solution_errors.csv'),'TextType','string');
K=readtable(fullfile(stageRoot,'sensitivity','core','formal','gradient_errors.csv'),'TextType','string');
V=figure_style();clr=V.models;neutral=V.neutral;
methods=["T1","FRC1","FRC2"];marks={'^','d','s'};styles={':','-.','-'};
soils={"Clay","Sand 55%","Sand 85%"};geoMarkers={'o','s','^'};loadStyles={':','--','-'};
qnames=["displacement","rotation","fixed_moment","max_moment"];
qlabels={'Displacement','Rotation','Moment at z/L = 0.37','Maximum moment'};
reg=struct([]);

[f,t]=canvas(2,2,180,130);
ax=nexttile(t);hold(ax,'on');
xx=linspace(5,10,100);fill(ax,[xx fliplr(xx)],[2*xx fliplr(6*xx)],[.94 .94 .94],'EdgeColor','none');
for g=1:3
 d=D(D.geometry_id==g,:);scatter(ax,d.D0_m(1),d.L_m(1),50,V.geometryColors(g,:),geoMarkers{g},'filled');
 text(ax,d.D0_m(1)+.22,d.L_m(1),sprintf('G%d',g),'FontName','Times New Roman','FontSize',9);
end
xlabel(ax,'Nominal diameter (m)');ylabel(ax,'Embedded length (m)');xlim(ax,[5 10]);ylim(ax,[10 62]);panel(ax,'a');
ax=nexttile(t);hold(ax,'on');
for g=1:3,d=D(D.geometry_id==g,:);plot(ax,d.L_m(1)/d.D0_m(1),d.h_m(1)/d.D0_m(1),geoMarkers{g},'Color',V.geometryColors(g,:),'MarkerFaceColor',V.geometryColors(g,:),'MarkerSize',7,'DisplayName',sprintf('G%d',g));end
xlabel(ax,'L/D_0');ylabel(ax,'h/D_0');xlim(ax,[2 6]);ylim(ax,[5 15]);legend(ax,'Location','northwest','Orientation','horizontal');panel(ax,'b');
ax=nexttile(t);hold(ax,'on');
for k=1:3,d=sortrows(D(D.soil_id==k,:),'D0_m');plot(ax,d.D0_m,d.Href_N/1e6,'Color',V.soilColors(k,:),'LineStyle',loadStyles{k},'Marker',geoMarkers{k},'LineWidth',1.4,'DisplayName',soils{k});end
xlabel(ax,'Nominal diameter (m)');ylabel(ax,'Reference force (MN)');xlim(ax,[6.3 9.2]);legend(ax,'Location','northwest','Orientation','vertical');panel(ax,'c');
ax=nexttile(t);hold(ax,'on');
a=unique(P(:,{'diameter_step','load_fraction'}));scatter(ax,100*a.diameter_step,a.load_fraction,55,V.qualitative(1,:),'o','filled');
xlabel(ax,'Diameter change (%)');ylabel(ax,'H/H_{ref}');xlim(ax,[-12 12]);ylim(ax,[0 1.1]);xticks(ax,[-10 2.5 5 10]);yticks(ax,[.1 .5 1]);panel(ax,'d');
reg=finish(reg,f,'model_domain',out,{D,a},{'design_matrix','load_update_grid'},'H1','Coverage of geometry and force normalization');

[f,t]=canvas(2,3,180,137);
for j=1:2
 for k=1:3
  ax=nexttile(t);hold(ax,'on');
  for l=1:3
   lf=[.1 .5 1];a=P(P.geometry_id==3&P.soil_id==k&P.quantity==qnames(j)&P.method=="T1"&P.load_fraction==lf(l),:);a=sortrows(a,'diameter_step');
   plot(ax,100*a.diameter_step,100*(a.frozen_response./a.reference_response-1),'Color',V.qualitative(l,:),'LineStyle',loadStyles{l},'Marker',geoMarkers{l},'MarkerFaceColor','white','MarkerSize',3.5,'LineWidth',1.4,'DisplayName',sprintf('H/H_{ref} = %g',lf(l)));
   endValues(l)=100*(a.frozen_response(end)/a.reference_response(end)-1);
  end
  yline(ax,0,':','Color',[.5 .5 .5],'HandleVisibility','off');xlabel(ax,'Diameter change (%)');ylabel(ax,[qlabels{j} ' bias (%)']);
  xlim(ax,[-11 15]);top_margin(ax,.16);endpoint_labels(ax,10,11.6,endValues,lf);
  condition(ax,soils{k});panel(ax,char('a'+(j-1)*3+k-1));
 end
end
reg=finish(reg,f,'load_output_discrepancy',out,{P(P.geometry_id==3&P.method=="T1",:)},{'paired_outputs'},'H1','Load-dependent finite geometry discrepancies');

[f,t]=canvas(2,2,180,132);
for j=1:3
 ax=nexttile(t);hold(ax,'on');
 for m=1:3
  a=P(P.geometry_id==3&P.quantity==qnames(j)&P.method==methods(m),:);v=sort(100*a.output_scaled_error);v=v(isfinite(v));
  model_stairs(ax,max(v,1e-12),(1:numel(v))/numel(v)*100,clr.(methods(m)),styles{m},marks{m},methods(m));
 end
 set(ax,'XScale','log');xlabel(ax,[qlabels{j} ' error (%)']);ylabel(ax,'Cumulative cases (%)');xline(ax,1,':','Color',[.5 .5 .5],'HandleVisibility','off');xline(ax,5,':','Color',[.65 .65 .65],'HandleVisibility','off');ylim(ax,[0 102]);panel(ax,char('a'+j-1));
 if j==2,legend(ax,'Location','southoutside','Orientation','horizontal');end
end
ax=nexttile(t);hold(ax,'on');
outsideX=[];outsideY=[];insideCounterexample=[];
for j=1:2
 a=sortrows(P(P.geometry_id==3&P.quantity==qnames(j)&P.method=="T1",:),'path_id');b=sortrows(P(P.geometry_id==3&P.quantity==qnames(j)&P.method=="FRC2",:),'path_id');
 scatter(ax,max(100*a.output_scaled_error,1e-12),max(100*b.output_scaled_error,1e-12),28,V.outputColors(j,:),geoMarkers{j},'DisplayName',qlabels{j});
 outside=~logical(b.response_domain);
 outsideX=[outsideX;max(100*a.output_scaled_error(outside),1e-12)];
 outsideY=[outsideY;max(100*b.output_scaled_error(outside),1e-12)];
 if j==1
  ce=logical(b.response_domain)&~logical(b.pass_1pct);
  assert(nnz(ce)==1,'Review the within-range counterexample annotation against the current results.');
  insideCounterexample=[100*a.output_scaled_error(ce),100*b.output_scaled_error(ce)];
 end
end
scatter(ax,outsideX,outsideY,44,[.45 .45 .45],'x','LineWidth',1.1,'DisplayName','Outside response range');
plot(ax,[1e-3 1e2],[1e-3 1e2],':','Color',[.45 .45 .45],'HandleVisibility','off');
yline(ax,1,'--','Color',[.25 .25 .25],'LineWidth',.8,'HandleVisibility','off');
plot(ax,[.25 insideCounterexample(1)],[8 insideCounterexample(2)],'-','Color',[.2 .2 .2],'LineWidth',.7,'HandleVisibility','off');
scatter(ax,insideCounterexample(1),insideCounterexample(2),65,[.15 .15 .15],'o','LineWidth',.8,'HandleVisibility','off');
set(ax,'XScale','log','YScale','log');xlim(ax,[1e-3 1e2]);ylim(ax,[1e-9 1e2]);
text(ax,.025,.98,'Clay, +10%, H/H_{ref} = 1','Units','normalized','VerticalAlignment','top','FontName','Times New Roman','FontSize',8,'Color',[.2 .2 .2]);
xlabel(ax,'T1 output error (%)');ylabel(ax,'FRC2 output error (%)');legend(ax,'Location','southoutside','Orientation','horizontal','NumColumns',2,'FontSize',8);panel(ax,'d');set(ax,'XMinorGrid','off','YMinorGrid','off');
reg=finish(reg,f,'predictive_accuracy',out,{P(P.geometry_id==3,:)},{'heldout_predictions'},'H1','Output prediction on the held-out geometry');

[f,t]=canvas(2,3,180,137);
for j=1:2
 for k=1:3
  ax=nexttile(t);hold(ax,'on');
  for l=1:3
   lf=[.1 .5 1];a=sortrows(S(S.geometry_id==3&S.quantity==qnames(j)&S.soil_id==k&S.load_fraction==lf(l),:),'soil_step');
   plot(ax,100*a.soil_step,a.absolute_remainder,'Color',V.qualitative(l,:),'LineStyle',loadStyles{l},'Marker',geoMarkers{l},'MarkerFaceColor','white','MarkerSize',3.5,'LineWidth',1.4,'DisplayName',sprintf('H/H_{ref} = %g',lf(l)));
   text(ax,11.05,a.absolute_remainder(end),sprintf('%g',lf(l)),'FontName','Times New Roman','FontSize',8,'Color',neutral,'VerticalAlignment','middle');
   if l==3&&height(a)>0,plot(ax,100*a.soil_step,a.absolute_remainder(end)*(a.soil_step/a.soil_step(end)).^2,':','Color',V.reference,'HandleVisibility','off');end
  end
  set(ax,'XScale','log','YScale','log');xticks(ax,[2.5 5 10]);xticklabels(ax,{'2.5','5','10'});xlabel(ax,'Remaining \DeltaD_s/D_0 (%)');
  if j==1,ylabel(ax,'Absolute remainder (m)');else,ylabel(ax,'Absolute remainder (rad)');end
  if strcmp(ax.XScale,'log'),xlim(ax,[2.2 15]);else,xlim(ax,[-11 13]);end
  top_margin(ax,.16);yticks(ax,10.^(ceil(log10(ax.YLim(1))):2:floor(log10(ax.YLim(2)))));condition(ax,soils{k});panel(ax,char('a'+(j-1)*3+k-1));
 end
end
reg=finish(reg,f,'finite_step_remainder',out,{S(S.geometry_id==3,:)},{'fixed_beam_remainders'},'H1','Remainder scaling along a fixed-beam update path');

[f,t]=canvas(2,2,180,137);groupColors=[V.channelColors(1,:);V.qualitative(3,:);V.intermediate];
for j=1:2
 ax=nexttile(t);a=sortrows(F(F.geometry_id==3&F.quantity==qnames(j)&F.load_fraction==1,:),{'soil_id','diameter_step'});
 b=bar(ax,100*[a.p_main a.other_main a.interaction]./abs(a.Q11),'stacked');
 for k=1:3,b(k).FaceColor=groupColors(k,:);b(k).EdgeColor=[.15 .15 .15];b(k).LineWidth=.6;end
 xticks(ax,1:height(a));labels=strings(height(a),1);for k=1:height(a),labels(k)=sprintf('S%d %+g%%',a.soil_id(k),100*a.diameter_step(k));end
 xticklabels(ax,labels);xtickangle(ax,40);shortq={'v_0','\theta_0'};ylabel(ax,[shortq{j} ' contribution (% of |Q_U|)']);panel(ax,char('a'+j-1));
 if j==2,legend(ax,{'p update','Other updates','Interaction'},'Location','southoutside','Orientation','horizontal','FontSize',8);end
end
for j=1:2
 ax=nexttile(t);hold(ax,'on');
 for k=1:3
  a=F(F.quantity==qnames(j)&F.soil_id==k,:);scatter(ax,100*(a.p_main+a.other_main)./abs(a.Q11),100*a.interaction./abs(a.Q11),28,V.soilColors(k,:),geoMarkers{k},'DisplayName',soils{k});
 end
 xline(ax,0,':','HandleVisibility','off');yline(ax,0,':','HandleVisibility','off');xlabel(ax,'Main effects (% of |Q_U|)');shortq={'v_0','\theta_0'};ylabel(ax,[shortq{j} ' interaction (% of |Q_U|)']);panel(ax,char('c'+j-1));
 if j==2,legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);end
end
reg=finish(reg,f,'reaction_interactions',out,{F},{'factorial_equilibria'},'H1','Channel update effects and nonlinear interaction');

[f,t]=canvas(2,2,180,137);
for j=1:2
 ax=nexttile(t);hold(ax,'on');
 for k=1:3
  a=sortrows(M(M.quantity==qnames(j)&M.soil_id==k,:),'path_id');b=sortrows(P(P.quantity==qnames(j)&P.soil_id==k&P.method=="T1",:),'path_id');
  scale=a.D0_m./abs(b.reference_response);scatter(ax,a.source_part.*scale,a.transfer_part.*scale,26,V.soilColors(k,:),geoMarkers{k},'DisplayName',soils{k});
 end
 xline(ax,0,':','HandleVisibility','off');yline(ax,0,':','HandleVisibility','off');xlabel(ax,'Scaled source contribution');ylabel(ax,'Scaled transmission');panel(ax,char('a'+j-1));
 if j==2,legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);end
end
for k=1:2
 ax=nexttile(t);hold(ax,'on');
 for l=1:3
  lf=[.1 .5 1];a=sortrows(X(X.geometry_id==3&X.soil_id==k&X.quantity=="displacement"&X.load_fraction==lf(l)&X.diameter_step==.1,:),'path_s');
  plot(ax,a.path_s,a.derivative/a.derivative(1),'Color',V.qualitative(l,:),'LineStyle',loadStyles{l},'Marker',geoMarkers{l},'LineWidth',1.4,'DisplayName',sprintf('H/H_{ref} = %g',lf(l)));
 end
 top_margin(ax,.18);xlabel(ax,'Update-path coordinate');ylabel(ax,'g(s)/g(0)');condition(ax,soils{k});panel(ax,char('c'+k-1));
 if k==2,lg=legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);lg.Layout.Tile='south';end
end
reg=finish(reg,f,'source_transmission',out,{M,X},{'derivative_decomposition','path_derivatives'},'H1','Source and transmission changes along finite updates');

[f,t]=canvas(2,2,180,135);A=C(C.geometry_id==3,:);costnames={'t1_extra_s','frc1_extra_s','frc2_extra_s'};
for p=1:2
 ax=nexttile(t);hold(ax,'on');
 for m=1:3
  if p==1,v=A.warm_full_extra_s./A.(costnames{m});else,v=(A.frozen_s+A.warm_full_extra_s)./(A.frozen_s+A.(costnames{m}));end
  v=sort(v(isfinite(v)&v>0));model_stairs(ax,v,(1:numel(v))/numel(v)*100,clr.(methods(m)),styles{m},marks{m},methods(m));
 end
 xline(ax,1,':','Color',[.5 .5 .5],'HandleVisibility','off');ylabel(ax,'Cumulative cases (%)');
 if p==1,xlabel(ax,'Marginal time ratio, full Newton / method');else,xlabel(ax,'Total time ratio including frozen solve');end
 panel(ax,char('a'+p-1));if p==2,legend(ax,'Location','southoutside','Orientation','horizontal');end
end
ax=nexttile(t);hold(ax,'on');v=A.warm_linear_solves;
for m=1:2,scatter(ax,ones(height(A),1)*m,m*ones(height(A),1),25,clr.(methods(m+1)),marks{m+1},'filled');end
scatter(ax,3+linspace(-.13,.13,height(A))',v,23,clr.Newton,'x');xticks(ax,1:3);xticklabels(ax,{'FRC1','FRC2','Full Newton'});xlim(ax,[.5 3.5]);ylim(ax,[.8 5.2]);ylabel(ax,'Linear solves per target update');panel(ax,'c');
ax=nexttile(t);hold(ax,'on');
for m=1:3
 a=sortrows(P(P.geometry_id==3&P.quantity=="displacement"&P.method==methods(m),:),'path_id');b=sortrows(A,'path_id');
 scatter(ax,b.(costnames{m})./b.warm_full_extra_s,max(100*a.output_scaled_error,1e-12),29,clr.(methods(m)),marks{m},'DisplayName',methods(m));
end
set(ax,'YScale','log');xline(ax,1,':','HandleVisibility','off');yline(ax,1,':','HandleVisibility','off');xlabel(ax,'Marginal time / full Newton time');ylabel(ax,'Displacement error (%)');legend(ax,'Location','southoutside','Orientation','horizontal');panel(ax,'d');
reg=finish(reg,f,'approximation_cost',out,{C,P(P.geometry_id==3,:)},{'measured_costs','heldout_errors'},'H1','Accuracy and cost from a common initial equilibrium');

[f,t]=canvas(2,2,180,132);
for j=1:2
 for m=1:2
  ax=nexttile(t);hold(ax,'on');method=methods(m+1);
  for k=1:3
   a=sortrows(P(P.geometry_id==3&P.soil_id==k&P.quantity==qnames(j)&P.method==method,:),'path_id');b=sortrows(C(C.geometry_id==3&C.soil_id==k,:),'path_id');
   if m==1,rr=b.frc1_residual;else,rr=b.frc2_residual;end
   scatter(ax,max(rr,1e-15),max(100*a.output_scaled_error,1e-12),30,V.soilColors(k,:),geoMarkers{k},'HandleVisibility','off');
  end
  set(ax,'XScale','log','YScale','log');xlabel(ax,[char(method) ' normalised residual']);ylabel(ax,[qlabels{j} ' error (%)']);panel(ax,char('a'+(j-1)*2+m-1));
  if j==2&&m==2
   for k=1:3,plot(ax,nan,nan,'LineStyle','none','Marker',geoMarkers{k},'Color',V.soilColors(k,:),'MarkerSize',5,'DisplayName',soils{k});end
   legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);
  end
 end
end
reg=finish(reg,f,'residual_output_error',out,{C,P(P.geometry_id==3,:)},{'residuals','heldout_errors'},'H1','Residual diagnostics and measured target-output errors');

[f,t]=canvas(2,2,180,132);
ax=nexttile(t);a=N(N.check=="adjoint_solved_fd",:);semilogy(ax,1:height(a),max(a.value,1e-16),'o','Color',V.qualitative(1,:),'MarkerSize',5);hold(ax,'on');yline(ax,1e-4,'--','Color',[.5 .5 .5],'HandleVisibility','off');xlabel(ax,'Verification case');ylabel(ax,'Derivative relative difference');panel(ax,'a');
ax=nexttile(t);a=N(startsWith(N.check,"mesh_endpoint"),:);
for j=1:4,b=a(a.quantity==qnames(j),:);plot(ax,j+linspace(-.12,.12,height(b))',100*b.value,geoMarkers{mod(j-1,3)+1},'Color',V.outputColors(j,:));hold(ax,'on');end
xticks(ax,1:4);xticklabels(ax,{'v_0','\theta_0','M(0.37L)','M_{max}'});xlim(ax,[.7 4.3]);ylabel(ax,'Mesh response difference (%)');panel(ax,'b');
ax=nexttile(t);semilogy(ax,1:height(C),max(C.warm_max_output_error,1e-16),'x','Color',V.models.Newton,'MarkerSize',4);xlabel(ax,'Finite-update path');ylabel(ax,'Relative difference to zero start');panel(ax,'c');
ax=nexttile(t);semilogy(ax,1:height(K),max(K.value,1e-16),'o','Color',V.qualitative(1,:),'MarkerSize',5);xlabel(ax,'Key-module check');ylabel(ax,'Recorded check error');panel(ax,'d');
reg=finish(reg,f,'numerical_verification',out,{N,K,C},{'solution_errors','gradient_errors','warm_start'},'Implementation','Implementation and discretization checks');

[f,t]=canvas(2,2,180,132);
for j=1:2
 ax=nexttile(t);hold(ax,'on');
 for k=1:3,a=M(M.quantity==qnames(j)&M.soil_id==k,:);scatter(ax,max(100*a.quadrature_change,1e-12),max(100*a.integral_error,1e-12),26,V.soilColors(k,:),geoMarkers{k},'DisplayName',soils{k});end
 set(ax,'XScale','log','YScale','log');xlabel(ax,'Quadrature change (% of finite gap)');ylabel(ax,'Integral error (% of finite gap)');panel(ax,char('a'+j-1));
 if j==2,legend(ax,'Location','southoutside','Orientation','horizontal','FontSize',8);end
end
for j=1:2
 ax=nexttile(t);a=M(M.quantity==qnames(j),:);scatter(ax,a.exact_gap,a.path_integral,28,V.outputColors(j,:),'o');hold(ax,'on');lims=[min([a.exact_gap;a.path_integral]) max([a.exact_gap;a.path_integral])];plot(ax,lims,lims,':','Color',[.6 .6 .6]);
 if j==1,u='m';else,u='rad';end
 xlabel(ax,['Direct endpoint change (' u ')']);ylabel(ax,['Five-node path integral (' u ')']);panel(ax,char('c'+j-1));
end
reg=finish(reg,f,'path_integral',out,{M},{'path_integral_checks'},'H1','Finite-path integration and quadrature checks');

for j=1:3
 f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 18 15],'Renderer','painters');
 for m=1:3
  left=.111+(m-1)*.297;ax=axes(f,'Position',[left .196 .268 .742]);a=sortrows(P(P.quantity==qnames(j)&P.method==methods(m),:),{'soil_id','geometry_id','load_fraction','diameter_step'});
  matrix=reshape(100*a.output_scaled_error,4,[])';hold(ax,'on');
  cmap=parula(128);
  for rr=1:size(matrix,1),for cc=1:size(matrix,2)
   vv=log10(max(matrix(rr,cc),1e-10));ci=min(128,max(1,1+floor((vv+6)/8*128)));
   rectangle(ax,'Position',[cc-.5 rr-.5 1 1],'FaceColor',cmap(ci,:),'EdgeColor','none');
  end,end
  xlim(ax,[.5 4.5]);ylim(ax,[.5 27.5]);
  xticks(ax,1:4);xticklabels(ax,{'-10','2.5','5','10'});xlabel(ax,[char(methods(m)) ' diameter change (%)']);
  yticks(ax,1:27);labs=strings(27,1);n=0;
  for soil=1:3,for g=1:3,for h=[.1 .5 1],n=n+1;labs(n)=sprintf('S%d G%d H%.1f',soil,g,h);end,end,end
  if m==1,yticklabels(ax,labs);else,yticklabels(ax,[]);end;for cut=[9.5 18.5],line(ax,[.5 4.5],[cut cut],'Color',[1 1 1],'LineWidth',.85,'Tag','SoilBoundary');end;ax.FontSize=8;ax.YDir='reverse';panel(ax,char('a'+m-1));ax.FontSize=8;grid(ax,'off');
  if m~=3,continue;end
  cb=axes(f,'Position',[.245 .077 .56 .022]);hold(cb,'on');
  for kk=1:128,rectangle(cb,'Position',[-6+(kk-1)/128*8 0 8/128 1],'FaceColor',cmap(kk,:),'EdgeColor','none');end
  set(cb,'XLim',[-6 2],'YLim',[0 1],'XTick',[-6 -4 -2 0 2],'YTick',[],'FontName','Times New Roman','FontSize',8,'Box','on','LineWidth',.6,'TickDir','out');
  xlabel(cb,'log_{10} output error (%)','FontName','Times New Roman','FontSize',8);
 end
 reg=finish(reg,f,"complete_"+qnames(j),out,{P(P.quantity==qnames(j),:)},{'complete_prediction_matrix'},'H1',['Complete prediction errors for ' qlabels{j}]);
end

end

function [f,t]=canvas(nr,nc,w,h)
f=figure('Visible','off','Color','w','Units','centimeters','Position',[1 1 w/10 h/10],'Renderer','painters');
set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman','DefaultAxesFontSize',9,'DefaultTextFontSize',9,'DefaultLegendFontSize',8);
t=tiledlayout(f,nr,nc,'TileSpacing','loose','Padding','loose');
end
function panel(ax,letter)
set(ax,'FontName','Times New Roman','FontSize',9,'LineWidth',.75,'Box','off','TickDir','out');
grid(ax,'on');ax.GridAlpha=.11;ax.XMinorGrid='off';ax.YMinorGrid='off';
text(ax,0,1.015,['(' letter ')'],'Units','normalized','FontName','Times New Roman','FontSize',10.5,'FontWeight','bold','Clipping','off','VerticalAlignment','bottom','Tag','PanelLabel');
end
function condition(ax,label)
text(ax,1,1.015,char(label),'Units','normalized','HorizontalAlignment','right','VerticalAlignment','bottom','FontName','Times New Roman','FontSize',8.5,'Clipping','off');
end
function reg=finish(reg,f,id,out,tables,names,hyp,purpose)
finish_figure_style(f);
export_research_figure(f,id,tables,names);
reg=[reg;struct('figure_id',string(id),'hypothesis',string(hyp),'purpose',string(purpose))];
close(f);
end
function w17(T,path)
fid=fopen(path,'w');assert(fid>0);c=onCleanup(@()fclose(fid));fprintf(fid,'%s\n',strjoin(T.Properties.VariableNames,','));
for i=1:height(T)
 for j=1:width(T)
  if j>1,fprintf(fid,',');end
  v=T{i,j};
  if isnumeric(v),fprintf(fid,'%.17g',v);elseif islogical(v),fprintf(fid,'%d',v);else,fprintf(fid,'"%s"',strrep(string(v),'"','""'));end
 end
 fprintf(fid,'\n');
end
end

function top_margin(ax,fraction)
y=ylim(ax);if strcmp(ax.YScale,'log'),span=diff(log10(y));y=[10^(log10(y(1))-.025*span),10^(log10(y(2))+fraction*span)];else,y(2)=y(2)+fraction*diff(y);end;ylim(ax,y);
end

function endpoint_labels(ax,xend,xlabel,values,loads)
[v,order]=sort(values);range=diff(ylim(ax));gap=.122*range;positions=v;
for n=2:numel(v),positions(n)=max(positions(n),positions(n-1)+gap);end
for n=1:numel(v)
 if abs(positions(n)-v(n))>eps(range),plot(ax,[xend+.15 xlabel-.1],[v(n) positions(n)],'-','Color',[.45 .45 .45],'LineWidth',.5,'HandleVisibility','off');end
 text(ax,xlabel,positions(n),sprintf('%g',loads(order(n))),'FontName','Times New Roman','FontSize',8,'Color',[.22 .22 .22],'VerticalAlignment','middle');
end
end

function model_stairs(ax,x,y,color,style,marker,label)
stairs(ax,x,y,'Color',color,'LineStyle',style,'LineWidth',1.4,'HandleVisibility','off');
ii=unique(round(linspace(1,numel(x),6)));
plot(ax,x(ii),y(ii),'LineStyle','none','Color',color,'Marker',marker,'MarkerSize',3.5,'HandleVisibility','off');
plot(ax,nan,nan,'Color',color,'LineStyle',style,'Marker',marker,'MarkerSize',3.5,'LineWidth',1.4,'DisplayName',label);
end
