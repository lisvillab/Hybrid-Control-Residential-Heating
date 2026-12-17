%% EECS 563 | Professor follow-up: Phases 6D, 6E, 6F
% Standalone MATLAB, no toolboxes. Outputs CSVs and nine performance figures.
% Full prediction dwell constraint + legacy regression + cost/feasibility audit.
clear; close all; clc
outDir='phase6def_outputs'; if ~exist(outDir,'dir'), mkdir(outDir); end
names=["Daily cycle","Cold snap","Severe cold / R=75%"];
rFactors=[1 1 .75]; cold=[false true true]; ns=[1 2 4 6 8 10 12];
W=[.4 .4 .2]; ref=[47.5143 .3380 7.3571];
% Reproduce the original Phase 2 normalization from four constant outdoor cases.
outdoor=[-10;0;5;10]; base=zeros(4,3);
for i=1:4
    T=zeros(1,11521); T(1)=21; u=zeros(1,11520); state=0;
    for k=1:11520
        if T(k)<=20, state=1; elseif T(k)>=22, state=0; end
        u(k)=state; T(k+1)=T(k)+60*((outdoor(i)-T(k))/1e5+4000*state/1e7);
    end
    base(i,:)=[sum(u(1441:end))*4000*60/3.6e6/7,mean((T(1441:end-1)-21).^2),sum(abs(diff(u(1440:end))))/7];
end
assert(all(abs(mean(base,1)-ref)<5e-5));
Norm=table(outdoor,base(:,1),base(:,2),base(:,3),'VariableNames',{'OutdoorC','Energy','MSE','S'});
disp(Norm); disp(mean(base,1)); writetable(Norm,fullfile(outDir,'normalization_audit.csv'));


rows = struct([]);

for s = 1:3

    for c = ["Conventional","Optimal Fixed","Adaptive"]

        rows = [rows, simulate(names(s),rFactors(s), ...
            cold(s),c,13,1,"Hysteresis",W,ref)];

    end

    for n = ns

        for c = ["Soft","Hard"]

            rows = [rows, simulate(names(s),rFactors(s), ...
                cold(s),c,13,n,"Full",W,ref)];

        end

        fprintf('%s | n=%d done\n',names(s),n);

    end

    for N = [10 13]

        if N == 10
            nlist = [1 4];
        else
            nlist = [4 10];
        end

        for n = nlist

            for c = ["Soft","Hard"]

                rows = [rows, simulate(names(s),rFactors(s), ...
                    cold(s),c,N,n,"Legacy",W,ref)];

            end

        end

    end

end


A=struct2table(rows); writetable(A,fullfile(outDir,'results.csv'));
% Regression against Phase 6A: compare Np=10 legacy in daily/cold.
L=A(A.Mode=="Legacy" & A.Np==10 & A.Scenario~="Severe cold / R=75%",:);
knownJ=[.9398 .9732 .9398 .9578 1.0278 1.0300 1.0278 1.0219]';
knownS=[15.857142857 17.714285714 15.857142857 17 13.571428571 14.857142857 13.571428571 14.428571429]';
assert(all(abs(L.J-knownJ)<6e-5) && all(abs(L.S-knownS)<1e-7),'Phase 6A regression failed');
F=A(A.Mode=="Full",:); disp(F(:,{'Scenario','Controller','n','S','MaxS','J','Comfort','HardFallback','SoftViolating','DifferentFirstAction'}));
% Phase 6E: exact coefficient identity for every previous Phase 6B weight row.
weights=[.4 .4 .2;.6 .2 .2;.2 .6 .2;.25 .25 .5];
labels=["Baseline";"Energy priority";"Temperature priority";"Switching priority"];
alpha=weights.*[96/ref(1),1/ref(2),144/ref(3)];
Audit=table(labels,weights(:,1),weights(:,2),weights(:,3),alpha(:,1),alpha(:,2),alpha(:,3), ...
    'VariableNames',{'WeightCase','wE','wT','wS','alphaE','alphaT','alphaS'});
% Test exact identity with deterministic, arbitrary prediction data.
u=[0 1 1 1 0 0 1]; Tp=[20.4 20.7 21.2 21.5 21.7 21.4 21.1]; prev=1;
x=[96*mean(u),mean((Tp-21).^2),144*sum(abs(diff([prev u])))/numel(u)];
for i=1:4
    byStage=sum(alpha(i,1)*u+alpha(i,2)*(Tp-21).^2+alpha(i,3)*abs(diff([prev u])))/numel(u);
    assert(abs(byStage-sum(weights(i,:).*x./ref))<1e-12);
end
disp(Audit); writetable(Audit,fullfile(outDir,'objective_coefficients.csv'));
% Figures: identical Np and physical scenario within each dwell comparison.
cols=[0 .38 .68;.8 .22 .09]; metrics=["S","J","RMSE","Comfort","Calls","NoHardFeasible","JS","Energy","S"];
ylab=["Switches/day","Normalized cost J","RMSE (deg C)","Outside comfort (h/day)","Optimization calls / 7 days","Solves with no hard-feasible candidate","Weighted switching cost","Energy (kWh/day)","Actual switches/day"];
for m=1:numel(metrics)
    f=figure('Color','w','Name',char(metrics(m))); tiledlayout(1,3,'TileSpacing','compact');
    for s=1:3
        nexttile; hold on; grid on;
        for j=1:2
            cs=["Soft","Hard"]; B=sortrows(F(F.Scenario==names(s)&F.Controller==cs(j),:),'n');
            plot(B.n,B.(char(metrics(m))),'-o','Color',cols(j,:),'LineWidth',1.7,'DisplayName',cs(j));
        end
        if m==1
            plot(ns,ceil(1008./ns)/7,'k--','LineWidth',1.5,'DisplayName','Theoretical maximum');
        end
        xlabel('Minimum dwell n (10-min intervals)'); ylabel(ylab(m)); title(names(s)); xticks(ns);
        legend('Location','best');
    end
    exportgraphics(f,fullfile(outDir,sprintf('figure_%d_%s.png',m,metrics(m))),'Resolution',180);
end
fprintf('All actual dwell and switching-bound assertions passed. Full-mode selected plans meet predictive dwell.\n');

function z=simulate(name,rf,cold,ctrl,N,n,mode,W,ref)
R=.01; C=1e7; P=4000; dt=60; D=600; K=11520; first=1441;
a=exp(-D/(R*C)); b=R*P*(1-a); t=(0:K)*dt; out=weather(t,cold);
T=zeros(1,K+1); T(1)=21; u=zeros(1,K); state=0; age=n;
mpc=ctrl=="Soft"||ctrl=="Hard";
calls=0; locked=0; fb=0; nohard=0; softviol=0; bothdiff=0; bothfeas=0; predbad=0;
alpha=W.*[96/ref(1),1/ref(2),144/ref(3)];
if mpc
    q=double(dec2bin(0:2^N-1,N)-'0');
    for s=0:1
        sw=abs(diff([s*ones(size(q,1),1) q],1,2));
        valid=true(size(q,1),1);
        for d=1:min(n-1,N-1)
            valid=valid & ~any(sw(:,1:end-d)>0 & sw(:,1+d:end)>0,2);
        end
        if mode=="Full", mask=valid;
        else, mask=q(:,1)==s | all(q(:,1:n)==q(:,1),2); end
        vq=q(mask,:); resp=zeros(size(vq));
        for j=1:N
            resp(:,j)=b*vq(:,j);
            if j>1, resp(:,j)=resp(:,j)+a*resp(:,j-1); end
        end
        Q{s+1}=vq; SW{s+1}=sum(sw(mask,:),2); Resp{s+1}=resp; Valid{s+1}=valid(mask);
    end
end
for i=1:K
    count=i>=first;
    if ~mpc
        if ctrl=="Conventional", lo=20; hi=22;
        elseif ctrl=="Optimal Fixed", lo=20.4; hi=21.6;
        else
            o=min(10,max(-10,out(i)));
            lo=interp1([-10 0 5 10],[20.4 20.3 20.3 20.4],o);
            hi=interp1([-10 0 5 10],[21.6 21.6 21.7 21.6],o);
        end
        if T(i)<=lo, state=1; elseif T(i)>=hi, state=0; end
    elseif mod(i-1,10)==0
        if age<n, locked=locked+count;
        else
            calls=calls+count; ix=state+1; q=Q{ix};
            forecast=weather(t(i)+(0:N-1)*D,cold);
            base=zeros(1,N); tempSeed=T(i);
            for j=1:N, tempSeed=a*tempSeed+(1-a)*forecast(j); base(j)=tempSeed; end
            pred=Resp{ix}+base; vio=max(max(20-pred,pred-22),0);
            vv=sum(vio.^2,2); feasible=all(vio<=1e-9,2);
            cost=alpha(1)*sum(q,2)+alpha(2)*sum((pred-21).^2,2)+alpha(3)*SW{ix};
            [~,is]=min(cost+5*vv);
            if any(feasible)
                bothfeas=bothfeas+count; temp=cost; temp(~feasible)=inf; [~,ih]=min(temp);
                bothdiff=bothdiff+count*(q(is,1)~=q(ih,1));
            else
                nohard=nohard+count; elig=find(vv==min(vv)); [~,j]=min(cost(elig)); ih=elig(j);
            end
            if ctrl=="Soft", chosen=is; softviol=softviol+count*~feasible(chosen);
            else, chosen=ih; fb=fb+count*~any(feasible); end
            predbad=predbad+count*~Valid{ix}(chosen);
            next=q(chosen,1); if next~=state, state=next; age=0; end
        end
    end
    u(i)=state; T(i+1)=T(i)+dt*((out(i)-T(i))/(rf*R*C)+P*state/C);
    if mpc && mod(i,10)==0, age=age+1; end
end
x=T(first:K); E=sum(u(first:K))*P*dt/(3.6e6*7);
MSE=mean((x-21).^2); S=sum(abs(diff(u(first-1:K))))/7;
parts=W.*[E MSE S]./ref; gaps=diff(find(diff(u)~=0))*dt/60;
if isempty(gaps), mingap=nan; else, mingap=min(gaps); end
if mpc
    bound=ceil(1008/n)/7;
    assert(calls+locked==1008 && S<=bound+1e-10 && (isnan(mingap)||mingap>=10*n));
    if mode=="Full", assert(predbad==0); end
else
    N=nan; n=nan; bound=nan; calls=nan; locked=nan; nohard=nan; bothfeas=nan; bothdiff=nan; predbad=nan;
end
if ctrl~="Hard", fb=nan; end
if ctrl~="Soft", softviol=nan; end
z=struct('Scenario',name,'Controller',ctrl,'Mode',mode,'Np',N,'n',n,'Energy',E,'MSE',MSE,'RMSE',sqrt(MSE),'S',S, ...
    'Comfort',mean(x<20 | x>22)*24,'J',sum(parts),'JE',parts(1),'JT',parts(2),'JS',parts(3),'MaxS',bound, ...
    'MinGap_min',mingap,'Calls',calls,'Locked',locked,'NoHardFeasible',nohard,'HardFallback',fb,'SoftViolating',softviol, ...
    'BothFeasible',bothfeas,'DifferentFirstAction',bothdiff,'PredDwellViolation',predbad,'MinT',min(x),'MaxT',max(x));
end
function out=weather(t,cold)
h=t/3600; out=2+8*sin(2*pi*h/24)-12*(cold & h>=72 & h<120);
end
