function [shapley,leader,marginals,winner,gap,orders] = order_effects(response)
assert(isequal(size(response),[16 1]) && all(isfinite(response)));
scale = max(abs(response));
assert(scale>0);
orders = sortrows(perms(1:4));
powers = 2.^(0:3);
idx = 1+[zeros(24,1) cumsum(powers(orders),2)];
steps = diff(response(idx),1,2);
marginals = zeros(24,4);
for k = 1:4
    marginals(sub2ind([24,4],(1:24)',orders(:,k))) = steps(:,k);
end
shapley = mean(marginals,1);
assert(all(abs(sum(marginals,2)-(response(end)-response(1))) <= 1e-12*scale));
[mag,ranks] = sort(abs(marginals),2,'descend');
gap = (mag(:,1)-mag(:,2))/scale;
[overall,ranking] = sort(abs(shapley),'descend');
assert(all(gap>1e-12) && overall(1)-overall(2)>1e-12*scale,'order:UnresolvedRank','The two largest absolute effects are indistinguishable.');
leader = ranking(1);
winner = ranks(:,1);
end
