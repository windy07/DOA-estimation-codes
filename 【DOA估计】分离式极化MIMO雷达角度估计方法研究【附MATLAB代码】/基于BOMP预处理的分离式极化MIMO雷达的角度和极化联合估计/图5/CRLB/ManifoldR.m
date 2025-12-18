function y = ManifoldR(SnsrX,SnsrY,dt,dr,D,Theta,Gamma,Eta,lamda,a,b)


bb(1) =  -cos(Gamma);
bb(2) = exp(-j*2*pi/lamda*D*sin(Theta))* sin(Gamma)*cos(Theta)*exp(j*Eta);
a_t=exp(-j*2*pi/lamda*dt*a*sin(Theta));  %发射导向矢量
a_r=exp(-j*2*pi/lamda*dr*b*sin(Theta));   %接收导向矢量

A_mimo=kron(a_t,a_r) ;   %MIMO雷达的导向矢量
y=kron(A_mimo,bb.') ;  %极化MIMO雷达的导向矢量


