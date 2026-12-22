function u=midas_sensor(v,theta,H,h,a,EI,GA)
assert(all(a>=0));
b=min(a,h);
u=v-theta.*a+H.*(h.*b.^2/2-b.^3/6+(a-b).*h.^2/2)./EI+H.*b./GA;
end
