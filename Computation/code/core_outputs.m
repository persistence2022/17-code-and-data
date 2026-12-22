function [Q,E,peakz]=core_outputs(a,q,C)
ne=numel(a.z_m)-1;z=C.moment_section_ratio*a.z_m(end);
e=min(ne,floor(z/a.z_m(end)*ne)+1);h=a.z_m(e+1)-a.z_m(e);s=(z-a.z_m(e))/h;
[~,~,b]=pisa_shape(s,h);idx=[2*e-1,2*e,2*(ne+1)+e,2*e+1,2*e+2];
E=zeros(a.ndof,4);E(1,1)=1;E(2,2)=1;E(idx,3)=a.EI*b';
mom=a.EI*pisa_beam_curvature(a,q);[~,im]=max(abs(mom));
E(:,4)=sign(mom(im))*a.EI*a.B(im,:)';
Q=[q(1);q(2);E(:,3)'*q;abs(mom(im))];peakz=a.zq_m(im);
end
