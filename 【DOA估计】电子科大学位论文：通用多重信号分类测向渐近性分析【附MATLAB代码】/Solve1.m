function F = Solve1(eigVals_r,M,N,C,f)
K1=N-M;
F = K1*(eigVals_r( : ,1)/(eigVals_r( : ,1)-f))^2;
for k = 2:M+1
    F = F+(eigVals_r( : ,k)/(eigVals_r( : ,k)-f))^2;
end
F = ((F*C)/N)-1;