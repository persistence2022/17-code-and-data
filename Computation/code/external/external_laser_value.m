function u=external_laser_value(P,H,meta,a,nu,kappa)
if nargin<5,nu=.30;end
if nargin<6,kappa=.50;end
EI=meta.E_Pa*pi*(meta.D_m^4-meta.d_m^4)/64;
Kshear=kappa*meta.E_Pa/(2*(1+nu))*pi*(meta.D_m^2-meta.d_m^2)/4;h=meta.h_m;
if a<=h,bend=H*(h*a^2/2-a^3/6)/EI;else,bend=H*(a*h^2/2-h^3/6)/EI;end
u=P.v0-a*P.theta0+bend+H*min(a,h)/Kshear;
end
