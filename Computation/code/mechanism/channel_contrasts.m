function [effects,allocation,orders]=channel_contrasts(Q)
assert(size(Q,1)==16&&all(isfinite(Q),'all'),'A complete finite 16-vertex design is required.');
effects=zeros(size(Q));effects(1,:)=Q(1,:);orders=zeros(16,1);
for mask=1:15
 orders(mask+1)=sum(bitget(mask,1:4));
 value=zeros(1,size(Q,2));
 for subset=0:mask
  if bitand(subset,mask)~=subset,continue,end
  exponent=orders(mask+1)-sum(bitget(subset,1:4));
  value=value+(-1)^exponent*Q(subset+1,:);
 end
 effects(mask+1,:)=value;
end
allocation=zeros(4,size(Q,2));
for mask=1:15
 for factor=1:4
  if bitget(mask,factor),allocation(factor,:)=allocation(factor,:)+effects(mask+1,:)/orders(mask+1);end
 end
end
end
