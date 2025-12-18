%===============================参数设定===================================
clear;
M=8;%阵元数
c=3*10^8;%光速
f=3*10^9;%接受信号频率
lamda=c/f;%波长 
r=lamda/(4*sin(pi/8));%不模糊最大阵列半径
kp=100;%采样点数
fw=[150 200 60 100];%#ok<*NBRAK> %信号源方位角度0--360
fy=[50 30 20  10];%信号源俯仰角度0--60
fd=[80 45  60  75];%信号源极化幅度特性0--90
xw=[150 80 30  240];%信号源极化相位特性0--360
Num=length(fw);%信号源数
radian=pi/180;%弧度单位
rfw=fw*radian;%方位角弧度
rfy=fy*radian;%俯仰角弧度
rfd=fd*radian;%信号源极化幅度特性弧度
rxw=xw*radian;%信号源极化相位特性弧度
snr=15;      %信噪比
snr_num=10^(snr/20);%信噪比分贝数转化为正常倍数
step_fw=0.5;%方位角步进
step_fy=0.5;%俯仰角步进
%=============================空间导向矢量=================================
delay=ones(M,Num);%定义延迟矩阵
As=ones(M,Num);%定义阵列流型矢量矩阵
for m=1:M      %阵列流型矢量矩阵赋值
    for n=1:Num  
        delay(m,n)=(cos(rfw(n)-(m-1)*pi/4)*r*sin(rfy(n)))/c;%列向量延迟赋值
        As(m,n)=exp((-2*pi*f*1i).*delay(m,n));%阵列流型矢量赋值
    end      
end
A=ones(2*M,Num);%定义空间极化导向矢量
for n=1:Num   %空间极化导向矢量赋值
wfw=rfw(n);
wfy=rfy(n);
V=[-sin(wfw) cos(wfw)*cos(wfy);cos(wfw) cos(wfy)*sin(wfw)];%导向矢量
wfd=rfd(n);
wxw=rxw(n);
E=[cos(wfd);sin(wfd)*exp(1i*wxw)];%定义极化矢量
Ap=V*E;%极化导向矢量
A(:,n)=kron(As(:,n),Ap);%柯洛内特积
end
Asx=ones(M,Num);
Asy=ones(M,Num);
for n=1:M
Asx(n,:)=A(2.*n,:);
Asy(n,:)=A(2.*n-1,:);
end
Ass=Asx+2i*Asy;
%===========================空间信号矢量快拍===============================
sr=ones(Num,kp);%定义空间信号矢量实部
si=ones(Num,kp);%定义空间信号矢量虚部
s=ones(Num,kp);%定义空间信号矢量
%s_ce=0;       %空间信号矢量的测量量
for m=1:Num    %空间信号矢量赋值
    for n=1:kp        
        p1=rand(1,1);            %产生1*1随机数
        p2=rand(1,1);            %产生1*1随机数 
        sr(m,n)=sqrt(-2*snr_num*snr_num*log(p1))*cos(2*pi*p2); %实部赋值       
        si(m,n)=sqrt(-2*snr_num*snr_num*log(p1))*sin(2*pi*p2); %虚部赋值      
        s(m,n)=sr(m,n)+1i*si(m,n);   
        %s_ce=s_ce+s(m,n);   %空间信号矢量测量
    end
end
%abs(s_ce/kp)        %空间信号矢量测量结果
%===========================空间噪声矢量快拍===============================
wr=ones(M,kp);%定义空间噪声矢量实部
wi=ones(M,kp);%定义空间噪声矢量虚部
w=ones(M,kp);%定义空间噪声矢量
%w_ce=0;   %空间噪声矢量的测量量
for m=1:M      %空间噪声矢量的赋值
    for n=1:kp       
        p3=rand(1,1);      %产生1*1随机数
        p4=rand(1,1);      %产生1*1随机数   
        wr(m,n)=sqrt(-2*log(p3))*cos(2*pi*p4);%实部赋值        
        wi(m,n)=sqrt(-2*log(p3))*sin(2*pi*p4);%虚部赋值      
        w(m,n)=wr(m,n)+1i*wi(m,n);
        %ww=ww+w(m,n);%空间噪声矢量测量
    end
end
%abs(ww/kp)          %空间噪声矢量测量结果
%abs(sss)/abs(ww)    %信噪比计算结果
%===============================求协方差矩阵特征值================================
X=Ass*s+w;   %接受信号模型
X_zz=(Asx*s)'-2i*(Asy*s)'+w';  %转置
Rx=X(:,1)*X_zz(1,:); %协方差矩阵
Rx_p=zeros(size(Rx,1),size(Rx,2));%定义协方差矩阵的和
for m=1:kp   %协方差矩阵求和
    Rx=X(:,m)*X_zz(m,:);  %求一次的协方差矩阵  
    Rx_p=Rx_p+Rx;      %协方差矩阵求和
end
Rx_j=Rx_p/kp;  %求协方差矩阵除以快拍数的均值
y=size(Rx_j,1);%协方差矩阵的行数
P=eye(y);   %产生y阶单位阵
%计算A中上半对角线零的个数，确定是否跳出循环
for x=1:1:1000     %1000为循环足够大的次数
q=0;
    for n=1:1:y-1      %按照论文方法进行循环
        for m=n+1:1:y  
            if round(Rx_j(n,m))==0;%判断A（n,m）是否为零
                q=q+1;
            end
Y = eye(y);        %生成一个y阶对角矩阵，为U（p，k）做准备
B=Rx_j([n m],[n m]);   %取主子阵
b1=B(1,2);           
b2=B(1,1);
b3=B(2,2);
t1=sqrt((real(b1)^2)+(imag(b1)^2));    %分子
t2=real(b1)-imag(b1)*1i;           %分母
phi=asin(imag(b1)/t2);          %求角phi，未用到
tan=(2*t1/(b2-b3));
thet=atan(tan);            %求角2*theta
theta=thet/2;
Y(n,n)=cos(theta);
Y(n,m)=-sin(theta);
Y(m,n)=sin(theta)*(t2/t1);
Y(m,m)=cos(theta)*(t2/t1); %Y即U（p,k）
dds=Y'*Rx_j;
dds1=dds*Y;
Rx_j=Y'*Rx_j*Y;     %An
P=P*Y;          %特征向量
       end
    end
 if (2*q-y*y+y)==0
     break;       %通过q值来判断是否跳出循环
 end
end
T=real(diag(Rx_j));%取协方差矩阵的特征值
[T_sort,ss_T]=sort(T,'descend'); %对特征值进行排序并返回结果
%====================信源数估计，用到特征值和阵元数=========================
ld=0:7;
MDL=0:7;
 for n=0:(M-1);
     a=0;
     b=1;
 for m=(n+1):M
    a=a+T_sort(m);
    b=b*T_sort(m); 
 end
 aa1=(1/(M-n))*a;
 aa2=b^(1/(M-n));
 ld(n+1)=((1/(M-n))*a)/(b^(1/(M-n)));
 MDL(n+1)=kp*(M-n)*log(ld(n+1))+0.5*n*(2*M-n)*log(kp);
 end
[q1,hq]=min(MDL);
num_i=hq-1;   %信号个数
z=P(:,ss_T);  %特征向量排序
Vn=z(:,num_i+1:M);%噪声子空间
%==================================谱峰部分================================
fw_s=0:step_fw:360; %方位加步长
fy_s=0:step_fy:60;  %俯仰加步长
rfws=fw_s*radian;  
rfys=fy_s*radian;
Nu=length(fw_s);
Nuu=length(fy_s);
delay_s=ones(M,Nu*Nuu);%定义位置信息延迟变量
As_s=ones(M,Nu*Nuu);   %定义阵列流型矢量变量
DOA_d=ones(Nu,Nuu); %定义信号变量与噪声矩阵乘积的函数
for n=1:Nu                 %方位角
    for m=1:Nuu         %俯仰角
        for k=1:M    
        delay_s(k,(n-1)*Nuu+m)= (cos(rfws(n)-(k-1)*pi/4)*r*sin(rfys(m)))/c;%定义列向量延迟
        As_s(k,(n-1)*Nuu+m)=exp((-2*pi*f*1i).*delay_s(k,(n-1)*Nuu+m));%定义A列向量
        end
        G=(As_s(:,(n-1)*Nuu+m))'*(Vn*Vn')*As_s(:,(n-1)*Nuu+m);%空间导向矢量与噪声子空间的乘
        DOA_d(n,m)=real(det(G));%DOA参数估计函数的倒数
    end
end
DOA=1./DOA_d;%DOA估计参数函数
DOA_p=imregionalmax(DOA);%DOA参数峰值矩阵
figure(1);
mesh(fy_s,fw_s,DOA);%DOA估计图
%===================================谱峰搜索===============================
[fw_p,fy_p]=find(DOA_p==1);%将DOA中峰值的点坐标返回至o,p矩阵中
DOA_max=zeros(1,length(fw_p));%定义DOA估计中峰值数组
for n=1:length(fw_p)%将峰值顺序输入DOA_max中
        DOA_max(1,n)=DOA(fw_p(n),fy_p(n));
end
fw_j=zeros(1,num_i);%定义方位角结果
fy_j=zeros(1,num_i);%定义俯仰角结果
for n=1:num_i       
    [mem,pos]=max(DOA_max);%将峰值的最大值位置输入数组
    fw_j(1,n)=(fw_p(pos)-1)*step_fw;%按照位置确定方位角
    fy_j(1,n)=(fy_p(pos)-1)*step_fy;%确定俯仰角
    DOA_max(pos)=0;%定义该峰值为0，以便循环寻找最大值
end
fw_j %#ok<NOPTS>
fy_j %#ok<NOPTS>
rfw_j=fw_j*radian;
rfy_j=fy_j*radian; 
%=================================极化参数估计=============================
delay=ones(M,Num);%定义延迟矩阵
As=ones(M,Num);%定义阵列流型矢量矩阵
for m=1:M      %阵列流型矢量矩阵赋值
    for n=1:Num  
        delay(m,n)=(cos(rfw(n)-(m-1)*pi/4)*r*sin(rfy(n)))/c;%列向量延迟赋值
        As(m,n)=exp((-2*pi*f*1i).*delay(m,n));%阵列流型矢量赋值
    end      
end
A=ones(2*M,Num);%定义空间极化导向矢量
for n=1:Num   %空间极化导向矢量赋值
wfw=rfw(n);
wfy=rfy(n);
V=[-sin(wfw) cos(wfw)*cos(wfy);cos(wfw) cos(wfy)*sin(wfw)];%导向矢量
wfd=rfd(n);
wxw=rxw(n);
E=[cos(wfd);sin(wfd)*exp(1i*wxw)];%定义极化矢量
Ap=V*E;%极化导向矢量
A(:,n)=kron(As(:,n),Ap);%柯洛内特积
end
%===========================空间信号矢量快拍===============================
sr=ones(Num,kp);%定义空间信号矢量实部
si=ones(Num,kp);%定义空间信号矢量虚部
s=ones(Num,kp);%定义空间信号矢量
%s_ce=0;       %空间信号矢量的测量量
for m=1:Num    %空间信号矢量赋值
    for n=1:kp        
        p1=rand(1,1);            %产生1*1随机数
        p2=rand(1,1);            %产生1*1随机数 
        sr(m,n)=sqrt(-2*snr_num*snr_num*log(p1))*cos(2*pi*p2); %实部赋值       
        si(m,n)=sqrt(-2*snr_num*snr_num*log(p1))*sin(2*pi*p2); %虚部赋值      
        s(m,n)=sr(m,n)+1i*si(m,n);   
        %s_ce=s_ce+s(m,n);   %空间信号矢量测量
    end
end
%===========================空间噪声矢量快拍===============================
wr=ones(2*M,kp);%定义空间噪声矢量实部
wi=ones(2*M,kp);%定义空间噪声矢量虚部
w=ones(2*M,kp);%定义空间噪声矢量
%w_ce=0;   %空间噪声矢量的测量量
for m=1:2*M      %空间噪声矢量的赋值
    for n=1:kp       
        p3=rand(1,1);      %产生1*1随机数
        p4=rand(1,1);      %产生1*1随机数   
        wr(m,n)=sqrt(-2*log(p3))*cos(2*pi*p4);%实部赋值        
        wi(m,n)=sqrt(-2*log(p3))*sin(2*pi*p4);%虚部赋值      
        w(m,n)=wr(m,n)+1i*wi(m,n);
        %ww=ww+w(m,n);%空间噪声矢量测量
    end
end
%===============================求协方差矩阵特征值================================
X=A*s+w;   %接受信号模型
X_zz=X';  %转置
Rx=X(:,1)*X_zz(1,:); %协方差矩阵
Rx_p=zeros(size(Rx,1),size(Rx,2));%定义协方差矩阵的和
for m=1:kp   %协方差矩阵求和
    Rx=X(:,m)*X_zz(m,:);  %求一次的协方差矩阵  
    Rx_p=Rx_p+Rx;      %协方差矩阵求和
end
Rx_j=Rx_p/kp;  %求协方差矩阵除以快拍数的均值
y=size(Rx_j,1);%协方差矩阵的行数
P=eye(y);   %产生y阶单位阵
%计算A中上半对角线零的个数，确定是否跳出循环
for x=1:1:1000     %1000为循环足够大的次数
q=0;
    for n=1:1:y-1      %按照论文方法进行循环
        for m=n+1:1:y  
            if round(Rx_j(n,m))==0;%判断A（n,m）是否为零
                q=q+1;
            end
Y = eye(y);        %生成一个y阶对角矩阵，为U（p，k）做准备
B=Rx_j([n m],[n m]);   %取主子阵
b1=B(1,2);           
b2=B(1,1);
b3=B(2,2);
t1=sqrt((real(b1)^2)+(imag(b1)^2));    %分子
t2=real(b1)-imag(b1)*1i;           %分母
phi=asin(imag(b1)/t2);          %求角phi，未用到
tan=(2*t1/(b2-b3));
thet=atan(tan);            %求角2*theta
theta=thet/2;
Y(n,n)=cos(theta);
Y(n,m)=-sin(theta);
Y(m,n)=sin(theta)*(t2/t1);
Y(m,m)=cos(theta)*(t2/t1); %Y即U（p,k）
dds=Y'*Rx_j;
dds1=dds*Y;
Rx_j=Y'*Rx_j*Y;     %An
P=P*Y;          %特征向量
       end
    end
 if (2*q-y*y+y)==0
     break;       %通过q值来判断是否跳出循环
 end
end
T=real(diag(Rx_j));%取协方差矩阵的特征值
[T_sort,ss_T]=sort(T,'descend'); %对特征值进行排序并返回结果
%====================信源数估计，用到特征值和阵元数=========================
z=P(:,ss_T);  %特征向量排序
Vn=z(:,num_i+1:M);%噪声子空间
%=========================================================================
fd_j=1:num_i;
xw_j=1:num_i;
fd_jr=1:num_i;
xw_jr=1:num_i;
for k=1:num_i
delay_j=zeros(M,1);%定义极化信息估计时的延迟
As_j=zeros(M,1);%定义极化信息估计时的导向矢量
for m=1:M    %导向矢量赋值
    delay_j(m,1)= (cos(rfw_j(k)-(m-1)*pi/4)*r*sin(rfy_j(k)))/c ;  %定义列向量延迟
    As_j(m,1)=exp((-2*pi*f*1i).*delay_j(m,1));     %定义A列向量
end
wfw_j=rfw_j(k);
wfy_j=rfy_j(k);
V_j=[-sin(wfw_j) cos(wfw_j)*cos(wfy_j);cos(wfw_j) cos(wfy_j)*sin(wfw_j)]; 
A_j=kron(As_j(:,1),V_j);%空间极化导向矢量
G_j=A_j'*(Vn*Vn')*A_j;%空间导向矢量与噪声子空间的乘
y_j=size(G_j,1);%协方差矩阵的行数
P_j=eye(y_j);   %产生y阶单位阵
%计算A中上半对角线零的个数，确定是否跳出循环
for x=1:1:1000     %100为循环足够大的次数
q=0;
    for n=1:1:y_j-1      %按照论文方法进行循环
        for m=n+1:1:y_j  
            if round(G_j(n,m))==0;%判断A（n,m）是否为零
                q=q+1;
            end
Y = eye(y_j);        %生成一个y阶对角矩阵，为U（p，k）做准备
B_j=G_j([n m],[n m]);   %取主子阵
b1=B_j(1,2);           
b2=B_j(1,1);
b3=B_j(2,2);
t1=sqrt((real(b1)^2)+(imag(b1)^2));    %分子
t2=real(b1)-imag(b1)*1i;           %分母
phi=asin(imag(b1)/t2);          %求角phi，未用到
tan=(2*t1/(b2-b3));
thet=atan(tan);            %求角2*theta
theta=thet/2;
Y(n,n)=cos(theta);
Y(n,m)=-sin(theta);
Y(m,n)=sin(theta)*(t2/t1);
Y(m,m)=cos(theta)*(t2/t1); %Y即U（p,k）
dds=Y'*G_j;
dds1=dds*Y;
G_j=Y'*G_j*Y;     %An
P_j=P_j*Y;
       end
    end
 if (2*q-y_j*y_j+y_j)==0
     break;       %通过q值来判断是否跳出循环
 end
end
T_j=real(diag(G_j));
[T_sort_j,ss_j]=sort(T_j,'descend'); %对特征值进行排序并返回结果
E_j=P_j(:,ss_j(size(ss_j,1)));%噪声子空间
fd_jr(k)=atan(abs(E_j(2,1)/E_j(1,1)));%计算极化幅度信息
fd_j(k)=fd_jr(k)/radian;
xw_jr(k)=angle(E_j(2,1)/E_j(1,1));%计算极化相位信息
xw_j(k)=xw_jr(k)/radian;
end
fd_j %#ok<NOPTS>
xw_j %#ok<NOPTS>