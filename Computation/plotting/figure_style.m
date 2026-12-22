function S=figure_style()
S.models=struct('M0',[230 159 0]/255,'M1',[0 114 178]/255,...
 'T1',[204 121 167]/255,'FRC1',[86 180 233]/255,'FRC2',[0 158 115]/255,'Newton',rgb('263B55'));
S.intermediate=rgb('8172B2');
S.channelColors=palette({'4477AA','EE7733','228833','AA3377'});
S.channelStyles={'-','--','-.',':'};
S.channelMarkers={'o','s','^','d'};
S.geometryColors=palette({'4477AA','EE7733','228833','AA3377'});
S.soilColors=palette({'8C6BB1','D08B28','32A6A0'});
S.outputColors=palette({'0072B2','D55E00','009E73','CC79A7'});
S.sensorColors=palette({'0072B2','D55E00','009E73','CC79A7','56B4E9','B88700'});
S.lvdtColors=S.sensorColors(1:2,:);
S.policyColors=palette({'0072B2','D55E00','CC79A7'});
S.status=struct('pass',rgb('009E73'),'reject',rgb('D55E00'),'unavailable',rgb('F0C66A'));
S.meshColors=palette({'4477AA','66CCEE','228833'});
S.meshSizeColors=palette({'4477AA','228833'});
S.searchColors=palette({'56B4E9','0072B2','009E73'});
S.perturbColors=palette({'0072B2','D55E00','009E73'});
S.exponentColors=palette({'56B4E9','0072B2','CC79A7'});
S.variantColors=S.outputColors;
S.orderColors=S.channelColors;
S.qualitative=palette({'4477AA','EE7733','228833','AA3377','66CCEE','CCBB44','667799'});
S.observed=rgb('222222');S.reference=[.60 .60 .60];
S.neutral=[.22 .22 .22];
S.font='Times New Roman';S.axisFont=9;S.legendFont=8;S.panelFont=10.5;
end
function c=rgb(h)
c=[hex2dec(h(1:2)) hex2dec(h(3:4)) hex2dec(h(5:6))]/255;
end
function c=palette(h)
c=zeros(numel(h),3);for k=1:numel(h),c(k,:)=rgb(h{k});end
end
