function  [peak_val,peak_ind]=FindLocalPeak(x)
%函数说明：找出所有的局部峰值
%输入参数：矢量x
%输出参数：peak_val,峰值序列,从大到小排序，peak_ind,对应的下标
%Created by ZengCao,2007.3.13, 
a_x=x;
L=length(x);
a_x_min=min(a_x);
a_x_leftshift=[a_x(2:L),a_x_min];
a_x_rightshift=[a_x_min,a_x(1:(L-1))];
r1=a_x>a_x_leftshift;
r2=a_x>a_x_rightshift;
r3=r1.*r2;
%r3(1)=0;r3(L)=0;                %去掉边缘两点
if x(1)>x(2)
    r3(1)=1;
else
    r3(1)=0;
end
if x(L)>x(L-1)
    r3(L)=1;
else
    r3(L)=0;
end
peak_ind=find(r3);
peak_val=x(peak_ind);
peak_num=length(peak_val);
[peak_val,ind]=sort(peak_val);
peak_ind=peak_ind(ind);
peak_val=peak_val(peak_num:-1:1);
peak_ind=peak_ind(peak_num:-1:1);
