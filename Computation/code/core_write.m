function core_write(S,path)
if isempty(S)&&~istable(S),return,end
if isstruct(S),T=struct2table(S);else,T=S;end
columns=strings(height(T),width(T));
for j=1:width(T)
 v=T{:,j};
 if isnumeric(v),columns(:,j)=compose('%.17g',v);
 elseif islogical(v),columns(:,j)=string(double(v));
 else,columns(:,j)='"'+replace(string(v),'"','""')+'"';end
end
header=strjoin(T.Properties.VariableNames,',');
body=join(join(columns,',',2),newline,1);
payload=string(header)+newline;
if height(T)>0,payload=payload+body+newline;end
temporary=[path '.partial'];fid=fopen(temporary,'w','n','UTF-8');assert(fid>0);
try,fprintf(fid,'%s',payload);fclose(fid);catch ex,fclose(fid);rethrow(ex);end
[ok,msg]=movefile(temporary,path,'f');assert(ok,msg);
end
