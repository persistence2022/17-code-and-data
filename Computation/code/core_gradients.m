function tests=core_gradients(C)
tests=struct([]);[c,g]=design_config('Sand_D2t_Dr55');
a=pisa_assemble(c,g(1),g(2),g(3));q=1e-4*sin((1:a.ndof)');F=zeros(a.ndof,1);
[R,J]=pisa_residual(c,a,g(1),q,F);cc=c;cc.channel_diameters_m=repmat(g(1),1,4);
[R2,J2]=pisa_residual(cc,a,g(1),q,F);
tests=add(tests,'Equal channel diameters recover residual',norm(R-R2)/norm(R),1e-12);
tests=add(tests,'Equal channel diameters recover tangent',norm(J-J2,'fro')/norm(J,'fro'),1e-12);
cc.channel_diameters_m=[9.1 8.2 8.4 9.3];[~,Jh]=pisa_residual(cc,a,g(1),q,F);
v=sin((1:a.ndof)'*.7);eps=1e-8;
fd=(pisa_residual(cc,a,g(1),q+eps*v,F)-pisa_residual(cc,a,g(1),q-eps*v,F))/(2*eps);
tests=add(tests,'Hybrid channel tangent directional finite difference',norm(Jh*v-fd)/norm(fd),1e-5);
[Q,E]=core_outputs(a,q,C);qp=core_outputs(a,q+eps*v,C);qm=core_outputs(a,q-eps*v,C);
tests=add(tests,'Smooth output gradients',norm((qp(1:3)-qm(1:3))/(2*eps)-E(:,1:3)'*v)/norm(E(:,1:3)'*v),1e-7);
c.soil_diameter_m=8.2;aa=pisa_assemble(c,g(1),g(2),g(3));
tests=add(tests,'Fixed beam geometry preserves EI',abs(aa.EI/a.EI-1),0);
tests=add(tests,'Fixed beam geometry preserves GA',abs(aa.GA/a.GA-1),0);
loading=struct('H_N',[0;1e6],'M_Nm',[0;-g(4)*1e6]);c.soil_diameter_m=g(1);
r=solve_pisa(c,g(1),g(2),g(3),loading);F(1:2)=[1e6;-g(4)*1e6];co=core_correct(c,a,g(1),r.all_dofs(:,end),F,C);
qq=core_outputs(a,r.all_dofs(:,end),C);
tests=add(tests,'Zero-update FRC1 leaves smooth outputs unchanged',max(abs((co.Q(1:3,1)-qq(1:3))./qq(1:3))),1e-7);

end
function T=add(T,name,value,tol)
T=[T;struct('test',string(name),'value',value,'tolerance',tol)];
end
