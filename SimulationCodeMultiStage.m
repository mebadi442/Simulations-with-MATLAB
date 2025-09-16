% Simulation code for social design of control chart for a multi-stage queuing system 
% A case study of a two-stage fast food restaurant
clear
clc
tic

%% Parameters Setting
lambdat=[0.6*60;0.2*60;0.4*60]; %rate of customers arrival for usual weekdays (per hour)
mu0=[50;35]; % vector of in-control rates of service for all stages (in an hour)
mu1=[25;17.5]; % vector of out-of-control rates of service for all stages (in an hour)
teta=[1./8;1./8]; %vector of rates of occurance of an assignable cause for all stages (per hour)
H=12.*60;   % working hours (in minutes))
D=10000; %simulated days
TL=0; %time to locate an assignable cause
TR=0; %time to repair an assignable cause

%% Quality control procedures
s=length(mu0); %number of stages
re=1;
for alpha=0.01:0.01:1
    etta=exprnd(60./teta); %time in which a server changes to out of control state
    mu=mu0;
    TTR=-inf.*ones(s,1); %time of a true alarm which needs a reapir (for each server) 
    FA=zeros(D,s); %number of false alarms for server i at day k
    TA=zeros(D,s); %number of true alarms for server i at day k
    st=zeros(D,s); %state of server i at day k (0 or 1)
for k=1:D
    j=1; %counter of customers 
    a=[]; %vector of arrival times (in minutes)
    x=[]; %vector of service times (in minutes)
    t=[]; %vector of end times of service (in minutes)
    ws=[];%vector of waiting times in system (in minutes)
   lambda=lambdat(1); 
   a(1,1)=exprnd(60./lambda); %arrival time of customer 1 at stage 1
t0=0;
 while a(j,1)<H
x(j,1)=exprnd(60./mu(1)); %service time of customer j at stage 1 (in minutes)
t(j,1)=max(t0,a(j,1))+x(j,1); %end time of service for customer j at stage 1(in minutes)
t0=t(j,1);
if a(j,1)<240
   lambda=lambdat(1);
else if 240<a(j,1)<480
     lambda=lambdat(2);
    else lambda=lambdat(3);
    end
end
a1=exprnd(60./lambda);
j=j+1;
a(j,1)=a(j-1,1)+a1;
end
a(j)=[];
j=j-1;
   for j2=2:s
       t0=0;
       for j3=1:j
       a(j3,j2)=t(j3,j2-1); %arrival time of customer j3 at stage j2
       x(j3,j2)=exprnd(60./mu(j2)); %service time of customer j3 at stage j2 (in minutes)
       t(j3,j2)=max(t0,a(j3,j2))+x(j3,j2); %end time of service for customer j3 at stage j2(in minutes)
       t0=t(j3,j2);
       end
   end
N(k)=j; %number of cutomers at day k
if min(etta)<H
  for j2=1:s
    for j3=1:j  
    if t(j3,j2)>etta(j2) 
    mu(j2)=mu1(j2);
    x(j3,j2)=exprnd(60./mu(j2)); 
    end
    end
  end
  t0=0;
  for j3=1:j
  t(j3,1)=max(t0,a(j3,1))+x(j3,1); %end time of service for customer j at stage 1(in minutes)
  t0=t(j3,1);
  end
  for j2=2:s
       t0=0;
       for j3=1:j
       a(j3,j2)=t(j3,j2-1); %arrival time of customer j3 at stage j2
       t(j3,j2)=max(t0,a(j3,j2))+x(j3,j2); %end time of service for customer j3 at stage j2(in minutes)
       t0=t(j3,j2);
       end
   end   
end
 for i2=1:s
    if etta(i2)>H
     st(k,i2)=0;  
     etta(i2)=etta(i2)-H;
     else st(k,i2)=1;
     end
  end
n=N(k).*ones(1,s); %sampling size for server i at day k
sum=zeros(s,1);
for j2=1:s
for j3=1:j
sum(j2)=sum(j2)+x(j3,j2);
end
if (sum(j2)./n(j2))>chi2inv(1-alpha,2.*n(j2))./(2.*n(j2).*mu0(j2)./60) %control charts statistic
    if st(k,j2)==1;
        if TTR(j2)<k-((TL+TR)./H)
            TTR(j2)=k; %time of a true alarm which needs a reapir (reapair will be done after TL+TR hours)
        end
    TA(k,j2)=TA(k,j2)+1;
    else FA(k,j2)=FA(k,j2)+1;
    end
end
if k==TTR(j2)+((TL+TR)./H)
    mu(j2)=mu0(j2); %reset to in-control state after inspection and repair time
    etta(j2)=exprnd(60./teta(j2));
end;
end
for j2=1:s
for j3=1:j
    ws(j3,j2)=t(j3,j2)-a(j3,j2);
end;
end
  Ws(k,:)=mean(ws);
end ;
WS(re,:)=mean(Ws)
Res(re,2)=mean(N);
Res(re,3)=alpha;
NFAvec(re,:)=mean(FA);
NTAvec(re,:)=mean(TA);
ODvec(re,:)=mean(st);
Det(re,:)=NTAvec(re,:)./ODvec(re,:); %Detection power of chart
re=re+1;
end
toc

