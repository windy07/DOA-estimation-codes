function F = myfun(eigVals,miu,N,C)
F = 0;
for k = 1:N
    F = F+eigVals( : ,k)/(eigVals( : ,k)-miu);
end
F = ((F*C)/N)-1;