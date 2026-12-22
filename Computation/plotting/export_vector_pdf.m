function export_vector_pdf(f,path)

canvas=axes(f,'Units','normalized','Position',[0 0 1 1], ...
 'XLim',[0 1],'YLim',[0 1],'Visible','off', ...
 'HandleVisibility','off','Color','none');
cleanup=onCleanup(@()delete_if_valid(canvas));
patch(canvas,[0 1 1 0],[0 0 1 1],'w','EdgeColor','none','Clipping','off');
uistack(canvas,'bottom');drawnow;
exportgraphics(f,path,'ContentType','vector','BackgroundColor','white');
end

function delete_if_valid(h)
if isgraphics(h),delete(h);end
end
