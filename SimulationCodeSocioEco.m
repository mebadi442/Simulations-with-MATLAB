% Simulation code for socio-economic-statistical design of control chart for a restaurant system
clear
clc
tic

%% Parameters Setting
a=4; % fixed cost of sampling
b=0.2; % variable cost of sampling
CF=15; % cost per false alarm 
CLR=20; % cost for locating and repairing the assignable cause
lambda1=5; %rate of customers arrival for the low level (per hour)
lambda2=6.67; %rate of customers arrival for the normal level (per hour)
lambda3=10; %rate of customers arrival for the busy level (per hour)
mu0=20; %in-control rate of service in an hour
mu1=10; %out-of-control rate of service in an hour
teta=0.5./3; %rate of occurance of an assignable cause (per hour)
H=10.*60;   % working hours (in minutes)
NC=10000; %number of simulated cycles
TL=H./2; %time to locate an assignable cause
TR=H./2; %time to repair an assignable cause

%% Quality control procedures
re=1;
for p=0.05:0.05:1 %portion of sampling
for alpha=0.01:0.01:0.15
    cc=[]; %cycle cost
    ct=[]; %cycle time
    W=[];
for i=1:NC %cycle number
    i4=1;
    etta=exprnd(60./teta); %time in which process changes to out of control state
    mu=mu0;
    k=0; %number of day for cycle i
    al=0; %Alarm
    al1=0;
    k1=0;
    N=[];
    Ws=[];
    TA=[];
    FA=[];
   while al~=1
    k=k+1;
    j=1; %counter of customers at day k
    ar=[]; %vector of arrival times
    x=[];  %vector of service times
    t=[];   %vector of end times of service
    ws=[];   %vector of waiting times in system
    lambda=lambda3;
    ar(j)=exprnd(60./lambda); %arrival time of customer j
    N(k)=0; %number of customers at day k
    FA(k)=0; %number of false alarms at day k
    TA(k)=0; %number of true alarms at day k
    r=[];
    t0=0;
while ar(j)<H
x(j)=exprnd(60./mu); %service time of customer j (in minutes)
t(j)=max(t0,ar(j))+x(j); %end time of service for customer j (in minutes)
t0=t(j);
if ar(j)<240
   lambda=lambda3;
else if 240<ar(j) && ar(j)<480
     lambda=lambda1;
    else lambda=lambda2;
    end
end
a1=exprnd(60./lambda);
j=j+1;
ar(j)=ar(j-1)+a1;
end
ar(j)=[];
j=j-1;
N(k)=j;
if etta<i4.*H
  st(k)=1; %state of day i
  mu=mu1;
if N(k)~=0
 if t(1)>etta
 x(1)=exprnd(60./mu);
 t(1)=ar(1)+x(1);  
 end;
 for j2=2:j
 if t(j2)>etta
 x(j2)=exprnd(60./mu);
 t(j2)=max(t(j2-1),ar(j2))+x(j2);  
 end
 end
end
else
    i4=i4+1;
    st(k)=0;
end
n=ceil(N(k).*p); %sampling size at day i
r=randperm(N(k),n);
if al1~=1
summ=0;
for i2=1:length(r)
summ=summ+x(r(i2));
end
if (summ./n)>chi2inv(1-alpha,2.*n)./(2.*n.*mu0./60)
    if st(k)==1;
    TA(k)=TA(k)+1;
    al1=1;
    k1=k;
    else FA(k)=FA(k)+1;
    end
end
end
    if al1==1 && k==k1+(TL+TR)./H
        al=1;
    end
for k2=1:j
    ws(k2)=t(k2)-ar(k2);
end;
  Ws(k)=sum(ws); %sum of waiting times for day k
end ;
N1=N(1:k1);
T(i)=k;
cc(i)=a.*k1+b.*p.*sum(N1)+CF.*sum(FA)+CLR.*sum(TA); % observed cost of cycle i
ct(i)=T(i); % observed time of cycle i
W(i)=sum(Ws); %sum of waiting times for cycle i
end
EN=lambda1.*4+lambda2.*2+lambda3.*4; %E(N)
Res(re,1)=sum(cc)./sum(ct); % cycle average cost (in hour)
Res(re,2)=sum(W)./(EN.*sum(ct)); %cycle average waiting time
Res(re,3)=p;
Res(re,4)=alpha
re=re+1;
end
end
toc

