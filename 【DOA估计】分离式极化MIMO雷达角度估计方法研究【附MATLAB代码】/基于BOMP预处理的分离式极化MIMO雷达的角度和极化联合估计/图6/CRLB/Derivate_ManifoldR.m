function [y1 y2 y3] = Derivate_ManifoldR(SnsrX,SnsrY,dt,dr,D,Theta,Gamma,Eta,lamda,a,b)


bb(1) =  -cos(Gamma);
bb(2) = exp(-j*2*pi/lamda*D*sin(Theta))* sin(Gamma)*cos(Theta)*exp(j*Eta);
a_t=exp(-j*2*pi/lamda*dt*a*sin(Theta));  %发射导向矢量
a_r=exp(-j*2*pi/lamda*dr*b*sin(Theta));   %接收导向矢量


c1=-j*2*pi*dt/lamda*cos(Theta)*a;

c2=-j*2*pi*dr/lamda*cos(Theta)*b;

c3=-j*2*pi/lamda*D*cos(Theta)*exp(-j*2*pi/lamda*D*sin(Theta))* sin(Gamma)*cos(Theta)*exp(j*Eta)...
    -exp(-j*2*pi/lamda*D*sin(Theta))* sin(Gamma)*sin(Theta)*exp(j*Eta);   
cc3= [0;c3];

c4=[sin(Gamma); exp(-j*2*pi/lamda*D*sin(Theta))* cos(Gamma)*cos(Theta)*exp(j*Eta)]; 

c5=[0; j*exp(-j*2*pi/lamda*D*sin(Theta))* sin(Gamma)*cos(Theta)*exp(j*Eta)]; 



y1=kron(kron(c1.*a_t,a_r),bb.')+kron(kron(a_t,c2.*a_r),bb.')+kron(kron(a_t,a_r),cc3);

y2=kron(kron(a_t,a_r),c4);

y3=kron(kron(a_t,a_r),c5);




