function Cx=corr_matric(rho,M)
Cx=zeros(M);
for ii=1:M-1
    for jj=ii+1:M
        Cx(ii,jj)=rho^(jj-ii);
    end
end
Cx=Cx+eye(M)+Cx';