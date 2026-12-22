function check_order_effects
flags = dec2bin(0:15,4)-'0';
flags = fliplr(flags);
y = 100+flags*[3;-8;2;1];
[p,k,m,u,~,o] = order_effects(y);
assert(k==2 && all(u==2) && isequal(p,[3 -8 2 1]) && all(m==p,'all'));
[p,k,m,u,~,o] = order_effects(y+7*flags(:,1).*flags(:,2));
assert(isequal(p,[6.5 -4.5 2 1]) && k==1 && sum(u==1)==24);
assert(all(m(o(:,1)==2,2)==-8));
[p,k,~,u] = order_effects(y-6*flags(:,1).*flags(:,2));
assert(k==2 && all(u==2) && isequal(p,[0 -11 2 1]));
[p,k,~,u] = order_effects(flags*[5;4;2;1]+3*flags(:,1).*flags(:,2));
assert(k==1 && isequal(p,[6.5 5.5 2 1]) && sum(u==1)==12 && sum(u==2)==12);
caught = false;
try
    order_effects(flags*[1;1;0;0]);
catch ex
    caught = strcmp(ex.identifier,'order:UnresolvedRank');
end
assert(caught);
end
