function out=core_correct(c,a,D,q0,F,C)
t=tic;q=q0;out=struct('Q',NaN(4,2),'q',NaN(numel(q0),2),'time_s',NaN(1,2),'residual',NaN(1,2),'peakz',NaN(1,2),'method_status',strings(1,2));failed=false;
for k=1:2
 if failed,out.method_status(k)="upstream_correction_failed";continue,end
 try
 [R,J]=pisa_residual(c,a,D,q,F);S=a.S;
 dq=-S*((S'*J*S)\(S'*R));q=q+dq;
 assert(all(isfinite(q)),'Nonfinite correction state');
 [Q,~,peakz]=core_outputs(a,q,C);
 assert(all(isfinite(Q)),'Nonfinite correction output');
 out.Q(:,k)=Q;out.q(:,k)=q;
 rr=pisa_residual(c,a,D,q,F);out.residual(k)=norm(S'*rr,inf)/max(1,norm(S'*F,inf));out.peakz(k)=peakz;
 out.time_s(k)=toc(t);out.method_status(k)="finite";
 catch ex
  out.method_status(k)="failed_"+string(ex.message);failed=true;out.time_s(k)=toc(t);
 end
end
t=tic;q=q0;nlin=0;nr=0;converged=false;reason="";
for k=1:c.max_iterations
 [R,J]=pisa_residual(c,a,D,q,F);nr=nr+1;
 rel=norm(a.S'*R,inf)/max(1,norm(a.S'*F,inf));
 if rel<c.relative_tolerance,converged=true;break,end
 dq=-a.S*((a.S'*J*a.S)\(a.S'*R));nlin=nlin+1;alpha=1;
 while alpha>=c.line_search_min
  qt=q+alpha*dq;Rt=pisa_residual(c,a,D,qt,F);nr=nr+1;
  if norm(a.S'*Rt,2)<=(1-1e-4*alpha)*norm(a.S'*R,2),break,end
  alpha=alpha/2;
 end
 if alpha<c.line_search_min,reason="line_search_failed";break,end
 q=qt;
end
if ~converged&&strlength(reason)==0,reason="iteration_limit";end
out.warm_Q=core_outputs(a,q,C);out.warm_q=q;
out.warm_time_s=toc(t);out.warm_converged=converged;out.warm_reason=reason;
out.warm_linear_solves=nlin;out.warm_residual_evaluations=nr;out.warm_relative_residual=rel;
end
