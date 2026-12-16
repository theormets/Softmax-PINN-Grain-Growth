%% A05.2 - Saved PINN residual verification (read only; no training)
clear; clc; format long g;
rootDir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
outDir = fullfile(rootDir,'AC_PINN_2026_Verified_Work','02_Data_Verification');
if ~isfolder(outDir), mkdir(outDir); end
report = fullfile(outDir,'A05_2_PINN_Residual_Verification.txt');
if isfile(report), delete(report); end
diary(report); diary on;
rng(2026,'twister');
files = {'../training_2_4000.mat','training.mat','training_neumanBC.mat'};
labels = ["Earlier","Manuscript","Neumann"];
% Independent common test points; uniform in space AND time.
N = 6000; Nb = 400; chunk = 500;
Z = single([2*rand(2,N)-1; rand(1,N)]);
s = single(2*rand(1,Nb)-1); t = single(rand(1,Nb));
Zb = [ -ones(1,Nb,'single'),ones(1,Nb,'single'),s,s; ...
       s,s,-ones(1,Nb,'single'),ones(1,Nb,'single'); t,t,t,t];
rows = cell(6,16); residualDetails = cell(6,1); row=0;
fprintf('A05.2 | MATLAB %s | GPU available %d\n',version,canUseGPU);
fprintf('CPU evaluation; %d interior points; %d points per boundary side.\n',N,Nb);
fprintf('Residual units: eta/time; pooled RMSE over all phases and test points.\n');
for k=1:3
    path = fullfile(rootDir,files{k});
    v = whos('-file',path); avail = {v.name};
    if k==2, uf='snap_u'; ifield='snap_i'; else, uf='snap_pinnU'; ifield='snap_pinnI'; end
    names = {'A','B','L','kappa','alpha_t','x','y','etas0','plot_times',uf,ifield};
    if all(ismember({'netU_cpu','netI_cpu'},avail)), nn={'netU_cpu','netI_cpu'}; else, nn={'netU','netI'}; end
    S = load(path,names{:},nn{:});
    pars = [S.A,S.B,S.L,S.kappa,S.alpha_t];
    [X,Y]=meshgrid(S.x,S.y); XY=single([X(:)';Y(:)']);
    assert(isequal(size(S.etas0),[numel(S.y),numel(S.x),3]));
    assert(max(abs([min(S.x)+1,max(S.x)-1,min(S.y)+1,max(S.y)-1,S.plot_times(end)-1]))<1e-8,'Test domain assumption failed');
    for j=1:2
        row=row+1; tag=labels(k)+"-U";
        if j==2, tag=labels(k)+"-I"; end
        fprintf('\n========== %s ==========\n',tag);
        net=dlupdate(@gather,S.(nn{j}));
        rr=zeros(5,N); sumR=zeros(1,N); sumEta=zeros(1,N); lo=inf; hi=-inf;
        for a=1:chunk:N
            idx=a:min(a+chunk-1,N);
            [R,E,SQ]=dlfeval(@residuals,net,dlarray(Z(1,idx),'CB'),dlarray(Z(2,idx),'CB'),dlarray(Z(3,idx),'CB'),pars);
            rr(:,idx)=R; sumR(idx)=SQ; sumEta(idx)=sum(E,1)-1;
            lo=min(lo,min(E,[],'all')); hi=max(hi,max(E,[],'all'));
        end
        rmsR=sqrt(mean(rr,2));
        % Independent boundary derivative evaluation.
        bc2=0; bcmax=0;
        for a=1:chunk:size(Zb,2)
            idx=a:min(a+chunk-1,size(Zb,2));
            [gx,gy]=dlfeval(@boundaryGrad,net,dlarray(Zb(1,idx),'CB'),dlarray(Zb(2,idx),'CB'),dlarray(Zb(3,idx),'CB'));
            D=gx; D(:,idx>2*Nb)=gy(:,idx>2*Nb);
            bc2=bc2+sum(D.^2,'all'); bcmax=max(bcmax,max(abs(D),[],'all'));
        end
        bcRMSE=sqrt(bc2/(3*size(Zb,2)));
        % Compare network inference with every saved grid snapshot.
        if j==1, snaps=S.(uf); else, snaps=S.(ifield); end
        snRMSE=zeros(numel(S.plot_times),1); snMax=snRMSE;
        icRMSE=NaN;
        for p=1:numel(S.plot_times)
            P=zeros(3,size(XY,2));
            for a=1:4000:size(XY,2)
                idx=a:min(a+3999,size(XY,2));
                z=dlarray([XY(:,idx);repmat(single(S.plot_times(p)),1,numel(idx))],'CB');
                P(:,idx)=double(gather(extractdata(predict(net,z))));
            end
            E=permute(reshape(P,[3,numel(S.y),numel(S.x)]),[2 3 1]);
            D=E-double(gather(snaps{p}));
            snRMSE(p)=sqrt(mean(D.^2,'all')); snMax(p)=max(abs(D),[],'all');
            if p==1, icRMSE=sqrt(mean((E-double(gather(S.etas0))).^2,'all')); end
        end
        fprintf('R1 correct unconstrained : %.10e\n',rmsR(1));
        fprintf('R2 reversed unconstrained: %.10e\n',rmsR(2));
        fprintf('R3 reversed normalized   : %.10e\n',rmsR(3));
        fprintf('R4 correct normalized    : %.10e\n',rmsR(4));
        fprintf('R5 correct projected     : %.10e\n',rmsR(5));
        fprintf('R1 phase-sum residual RMSE: %.10e\n',sqrt(mean(sumR.^2)));
        fprintf('IC RMSE %.10e | BC RMSE %.10e | BC max %.10e\n',icRMSE,bcRMSE,bcmax);
        fprintf('Partition max %.10e | min eta %.10e | max eta %.10e\n',max(abs(sumEta)),lo,hi);
        fprintf('Saved snapshot inference comparison [time RMSE maxDiff]:\n'); disp([S.plot_times(:),snRMSE,snMax]);
        rows(row,:)={tag,rmsR(1),rmsR(2),rmsR(3),rmsR(4),rmsR(5),sqrt(mean(sumR.^2)),icRMSE,bcRMSE,bcmax,max(abs(sumEta)),lo,hi,mean(snRMSE),max(snMax),N};
        residualDetails{row}=struct('model',tag,'pointwiseMeanSquaredResidual',rr,'sumResidualR1',sumR,'partitionError',sumEta,'snapshotRMSE',snRMSE,'snapshotMax',snMax);
    end
    clear S net;
end
T=cell2table(rows,'VariableNames',{'Model','R1','R2','R3','R4','R5','R1SumRMSE','IC_RMSE','BC_RMSE','BC_Max','PartitionMax','MinEta','MaxEta','SnapshotMeanRMSE','SnapshotMaxDiff','NInterior'});
fprintf('\n===== COMBINED RESULTS =====\n'); disp(T);
writetable(T,fullfile(outDir,'A05_2_PINN_Residual_Comparison.csv'));
save(fullfile(outDir,'A05_2_PINN_Residual_Results.mat'),'T','residualDetails','Z','Zb','files','-v7.3');
fprintf('A05.2 COMPLETED\n'); diary off;

function [R,E,SQ]=residuals(net,X,Y,T,p)
    eta=forward(net,[X;Y;T]);
    for i=1:3
        e=eta(i,:);
        [ex,ey,et]=dlgradient(sum(e,'all'),X,Y,T,'EnableHigherDerivatives',true,'RetainData',true);
        exx=dlgradient(sum(ex,'all'),X,'EnableHigherDerivatives',true,'RetainData',true);
        eyy=dlgradient(sum(ey,'all'),Y,'EnableHigherDerivatives',true,'RetainData',true);
        if i==1, lap=exx+eyy; dtime=et; else, lap=[lap;exx+eyy]; dtime=[dtime;et]; end
    end
    E=double(gather(extractdata(eta)));
    lap=double(gather(extractdata(lap))); dtime=double(gather(extractdata(dtime)));
    A=p(1); B=p(2); L=p(3); kap=p(4); alpha=p(5);
    Q=A*E-B*E.^3-2*E.*(sum(E.^2,1)-E.^2);
    Gp=L/alpha*(Q+kap*lap); Gm=L/alpha*(-Q+kap*lap);
    r1=dtime-Gp; r2=dtime-Gm;
    r3=dtime-(Gm-E.*sum(Gm,1));
    r4=dtime-(Gp-E.*sum(Gp,1));
    r5=dtime-(Gp-mean(Gp,1));
    R=[mean(r1.^2,1);mean(r2.^2,1);mean(r3.^2,1);mean(r4.^2,1);mean(r5.^2,1)];
    SQ=sum(r1,1);
end
function [gx,gy]=boundaryGrad(net,X,Y,T)
    eta=forward(net,[X;Y;T]);
    for i=1:3
        [ex,ey]=dlgradient(sum(eta(i,:),'all'),X,Y,'RetainData',true);
        if i==1, gx=ex; gy=ey; else, gx=[gx;ex]; gy=[gy;ey]; end
    end
    gx=double(gather(extractdata(gx))); gy=double(gather(extractdata(gy)));
end
