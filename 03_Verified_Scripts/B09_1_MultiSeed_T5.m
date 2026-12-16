%% B09.1: three-seed robustness at T=5 (eight new runs)
% Seeds 2027 and 2028 independently initialized; seed 2026 loaded read-only.
% Original files are read only. Checkpoints contain CPU networks (not exact-resume state).
B08Mode='full'; B08T=5;
assert(any(strcmp(B08Mode,{'pilot','full'})),'Use pilot or full');
work=fileparts(fileparts(mfilename('fullpath')));
refdir=fullfile(work,'04_Additional_Experiments','B07_3_Thin_Interface_FDM','20261204_080152_690');
if ~exist('B08T','var'), B08T=5; end
assert(ismember(B08T,[5 10 20]),'Use B08T=5, 10 or 20');
assert(canUseGPU,'GPU is required for this training script');
assert(isfile(fullfile(work,'04_Additional_Experiments','B07_5_Thin_Interface_Convergence','20261204_095450_635','B07_5_Convergence.csv')),'Missing verified B07.5 convergence CSV');
if strcmp(B08Mode,'pilot'), nw=1000; ne=500; folder='B08_2de_TJ_Adaptive_Pilot'; else, nw=1000; ne=4000; folder='B09_1_MultiSeed_T5'; end
cfg=struct('mode',B08Mode,'lrDecayFactor',0.5,'seed',2026,'warmup',nw,'epochs',ne,'batchF',4096,'batchIC',4096,'batchBC',512,'interfaceFraction',0.6,'wIC',100,'wBC',10,'lr',1e-3,'checkpointEvery',100,'hiddenLayers',9,'width',40,'T',B08T);
cfg.adaptEvery=100; cfg.staticEpochs=100; cfg.candidatesPerBin=8192; cfg.timeBins=10;
rootOut=fullfile(work,'04_Additional_Experiments',folder,['run_' datestr(now,'yyyymmdd_HHMMSS')]); assert(~isfolder(rootOut),'Output directory already exists'); mkdir(rootOut); out=rootOut;
diary(fullfile(out,'B09_1_Report.txt')); diary on; clean=onCleanup(@() diary('off'));
fprintf('B09_1 %s | %s | %s\n',B08Mode,version,out); disp(cfg); disp(gpuDevice);
S=load(fullfile(refdir,'NAC_Extended.mat'),'p','x','y','result','times'); p=S.p; x=S.x; y=S.y; p.T=cfg.T;
assert(p.L==5 && p.alpha_t==1 && abs(p.kappa-0.0004)<1e-12 && abs(p.delta-0.04)<1e-12,'Incorrect reference parameters');
times=(0:1:cfg.T)'; idx=zeros(size(times));
for j=1:numel(times), [d,idx(j)]=min(abs(S.times-times(j))); assert(d<1e-8,'Missing reference time'); end
refs=S.result.snapshots(idx); clear S;
% Network input time is tau=t/T, all validation coordinates use tau.
% Independent common uniform and interface validation coordinates, not training pools.
rng(cfg.seed+99,'twister'); V=randInterior(6000); VI=interfacePoints(3000,p); VB=boundaryPoints(1600); VIC=randIC(10000);
save(fullfile(out,'Configuration.mat'),'cfg','p','V','VI','VB','VIC','times');
% Fixed validation draws from the original seed; audit against saved coordinates.
baselineDir=fullfile(work,'04_Additional_Experiments','B08_Thin_NAC_Full','run_20261204_124325');
extDir=fullfile(work,'04_Additional_Experiments','B08_2f_TJ_Adaptive_Full','run_20261204_172840');
C=load(fullfile(baselineDir,'Configuration.mat'));
assert(isequal(V,C.V)&&isequal(VI,C.VI)&&isequal(VB,C.VB)&&isequal(VIC,C.VIC),'Validation draws mismatch'); clear C;
allRows=table(); allPhysical=table();
for tag=["NAC_U","NAC_I","NAC_ITJ","NAC_A"]
    source=baselineDir; if any(tag==["NAC_ITJ","NAC_A"]), source=extDir; end
    B=load(fullfile(source,char(tag+"_Final.mat")),'snaps','times','p','cfg','row');
    assert(B.cfg.seed==2026 && B.cfg.epochs==ne && B.cfg.T==5 && isequal(B.times,times) && B.p.L==p.L && B.p.kappa==p.kappa);
    diag=physicalDiagnostics(tag,B.snaps,refs,x,y,times,p);
    allRows=[allRows;aggregateRow(B.row,diag,2026,refs{end},p)];
    diag.Seed=repmat(2026,height(diag),1); allPhysical=[allPhysical;diag]; clear B;
end
writetable(allRows,fullfile(rootOut,'B09_1_IndividualSeeds.csv'));
writetable(allPhysical,fullfile(rootOut,'B09_1_AllPhysical.csv'));
for seed=[2027 2028]
    cfg.seed=seed; normalized=true; eq="NAC";
    out=fullfile(rootOut,sprintf('seed_%d',seed)); mkdir(out);
    save(fullfile(out,'Configuration.mat'),'cfg','p','V','VI','VB','VIC','times');
    rng(seed,'twister'); net=makeNet(cfg,normalized); net=dlupdate(@gpuArray,net); m=[]; v=[];
    warmHistory=zeros(nw,1); warmTimer=tic;
    for k=1:nw
        z=randIC(cfg.batchIC); target=initialField(z,p);
        [loss,g]=dlfeval(@warmLoss,net,toDL(z),toDL(target));
        val=scalar(loss); assert(isfinite(val),'Nonfinite warmup');
        [net,m,v]=adamupdate(net,clip(g),m,v,k,cfg.lr); warmHistory(k)=val;
        if k==1||mod(k,100)==0, fprintf('Seed %d warmup %d/%d IC MSE %.6e\n',seed,k,nw,val); end
    end
    warmSeconds=toc(warmTimer); warmNet=net; cpuNet=dlupdate(@gather,warmNet);
    save(fullfile(out,'NAC_SharedWarmup.mat'),'cpuNet','warmHistory','cfg','p','warmSeconds');
    summary=table();
    for sampler=1:4
        tags=["NAC_U","NAC_I","NAC_ITJ","NAC_A"]; tag=tags(sampler);
        frac=cfg.interfaceFraction; if sampler==1, frac=0; end
        pool=[]; weightsI=[]; weightsTJ=[];
        % Reset optimizer for both samplers; shared warmup weights.
        net=warmNet; m=[]; v=[]; hist=zeros(ne,4); rng(cfg.seed+1,'twister');
        fprintf('\n=== %s ===\n',tag); timer=tic;
        for k=1:ne
            % Generate identical candidate draws for both samplers; select subset for I.
            zu=randInterior(cfg.batchF); zi=interfacePoints(cfg.batchF,p);
            % Preserve original IC/BC random sequence. Extra sampling has separate RNG state.
            z0=randIC(cfg.batchIC); u0=initialField(z0,p); [zb,nx,ny]=boundaryPoints(cfg.batchBC);
            oldState=rng; rng(cfg.seed+10000+k,'twister');
            nU=1638; nTJ=819; nI=cfg.batchF-nU-nTJ;
            if sampler==1
                z=zu;
            elseif sampler==2
                ni=round(frac*cfg.batchF); z=[zu(:,1:cfg.batchF-ni),zi(:,1:ni)];
            elseif sampler==3 || k<=cfg.staticEpochs
                z=[zu(:,1:nU),zi(:,1:1229),zi(:,2049:2458),staticTJ(nTJ,p)];
            else
                if isempty(pool)||mod(k-1,cfg.adaptEvery)==0
                    [pool,weightsI,weightsTJ]=adaptivePool(net,cfg);
                    fprintf('Adaptive refresh epoch %d | candidates %d | mean scores %.4g %.4g\n',k,size(pool,2),mean(weightsI),mean(weightsTJ));
                    save(fullfile(out,sprintf('AdaptivePool_epoch_%05d.mat',k)),'pool','weightsI','weightsTJ');
                end
                [ii,jj]=drawAdaptive(weightsI,weightsTJ,cfg,nI,nTJ);
                z=[zu(:,1:nU),pool(:,ii),pool(:,jj)];
            end
            rng(oldState); assert(size(z,2)==cfg.batchF);
            [loss,g,lp,li,lb]=dlfeval(@physicsLoss,net,toDL(z),toDL(z0),toDL(u0),toDL(zb),toDL(nx),toDL(ny),p,normalized,cfg);
            hist(k,:)=[scalar(loss),scalar(lp),scalar(li),scalar(lb)]; assert(all(isfinite(hist(k,:))),'Nonfinite training loss');
            lr=cfg.lr*0.5^floor((k-1)/max(1,round(ne/3))); [net,m,v]=adamupdate(net,clip(g),m,v,k,lr);
            if k==1||mod(k,50)==0, fprintf('%s %d/%d loss %.4e PDE %.4e IC %.4e BC %.4e\n',tag,k,ne,hist(k,:)); end
            if mod(k,cfg.checkpointEvery)==0||k==ne
                cpuNet=dlupdate(@gather,net); epoch=k; history=hist(1:k,:);
                % Separate checkpoints, so a failed write does not destroy a prior checkpoint.
                save(fullfile(out,sprintf('%s_epoch_%05d.mat',tag,k)),'cpuNet','epoch','history','cfg','p','normalized','frac');
            end
        end
        % Evaluate the final network, not merely its training loss.
        cpuNet=dlupdate(@gather,net);
        [rmse,part,minEta,maxEta,snaps]=gridMetrics(cpuNet,x,y,times,refs,p.T);
        ic=sqrt(mean((predictCPU(cpuNet,VIC)-double(initialField(VIC,p))).^2,'all'));
        [resU,resI,bc]=validate(net,V,VI,VB,p,normalized);
        row=table(tag,normalized,frac,ic,resU,resI,bc,mean(rmse(2:end)),rmse(end),part,minEta,maxEta,toc(timer), ...
            'VariableNames',{'Model','Normalized','InterfaceFraction','IC_RMSE','PDE_Uniform_RMSE','PDE_Interface_RMSE','BC_RMSE','MeanPositiveTimeRMSE','FinalRMSE','PartitionMax','MinEta','MaxEta','Seconds'});
        stationary=zeros(size(times)); intRMSE=zeros(size(times)); skill=nan(size(times));
        for j=1:numel(times)
            E=double(refs{j}); D=snaps{j}-E; sorted=sort(E,3,'descend'); mask=sorted(:,:,2)>=0.1;
            stationary(j)=sqrt(mean((E-double(refs{1})).^2,'all'));
            intRMSE(j)=sqrt(mean(D(repmat(mask,[1 1 3])).^2));
            if stationary(j)>0, skill(j)=1-rmse(j)/stationary(j); end
        end
        details=table(times,rmse,stationary,skill,intRMSE,'VariableNames',{'Time','RMSE','StationaryRMSE','Skill','InterfaceRMSE'});
        disp(details); writetable(details,fullfile(out,char(tag+"_TimeMetrics.csv")));
        diag=physicalDiagnostics(tag,snaps,refs,x,y,times,p); writetable(diag,fullfile(out,char(tag+"_Physical.csv"))); disp(diag);
        summary=[summary;row]; disp(row);
        save(fullfile(out,char(tag+"_Final.mat")),'cpuNet','hist','warmHistory','cfg','p','x','y','times','snaps','rmse','row','-v7.3');
        writetable(summary,fullfile(out,'B09_1_Summary.csv'));
        allRows=[allRows;aggregateRow(row,diag,seed,refs{end},p)];
        diag.Seed=repmat(seed,height(diag),1); allPhysical=[allPhysical;diag];
        writetable(allRows,fullfile(rootOut,'B09_1_IndividualSeeds.csv'));
        writetable(allPhysical,fullfile(rootOut,'B09_1_AllPhysical.csv'));
    end
end
assert(height(allRows)==12,'Expected 12 model-seed results');
assert(height(unique(allRows(:,{'Model','Seed'})))==12,'Duplicate model-seed results');
metrics={'IC_RMSE','PDE_Uniform_RMSE','PDE_Interface_RMSE','BC_RMSE','MeanPositiveTimeRMSE','FinalRMSE','PartitionMax','Seconds','FinalInterfaceRMSE','FinalAreaRelativeErrorPct','MeanTJAngleMAE','MeanTJPositionError','ValidTJCount'};
G=groupsummary(allRows,'Model',{'mean','std'},metrics); writetable(G,fullfile(rootOut,'B09_1_MeanStd.csv'));
P=table();
for seed=[2026 2027 2028]
    U=allRows(allRows.Seed==seed & allRows.Model=="NAC_U",:);
    I=allRows(allRows.Seed==seed & allRows.Model=="NAC_I",:);
    J=allRows(allRows.Seed==seed & allRows.Model=="NAC_ITJ",:);
    A=allRows(allRows.Seed==seed & allRows.Model=="NAC_A",:);
    P=[P;table(seed,100*(1-I.FinalRMSE/U.FinalRMSE),100*(1-J.MeanTJAngleMAE/I.MeanTJAngleMAE),100*(1-A.MeanTJAngleMAE/I.MeanTJAngleMAE),100*(1-J.MeanTJPositionError/I.MeanTJPositionError),100*(1-A.MeanTJPositionError/I.MeanTJPositionError),'VariableNames',{'Seed','I_vs_U_FinalRMSE_ReductionPct','ITJ_vs_I_AngleReductionPct','A_vs_I_AngleReductionPct','ITJ_vs_I_PositionReductionPct','A_vs_I_PositionReductionPct'})];
end
writetable(P,fullfile(rootOut,'B09_1_PairedEffects.csv'));
fprintf('\nB09.1 COMPLETE: %s\n',rootOut); disp(G); disp(P); diary off; clear clean;

function row=aggregateRow(row,M,seed,ref,p)
row.Seed=seed; pos=M(M.Time>0,:); fin=M(M.Time==max(M.Time),:); valid=pos.Valid;
row.FinalInterfaceRMSE=fin.InterfaceRMSE(1);
% Reference dominant-phase area at T=5, verified B07.3 benchmark.
[~,lab]=max(ref,[],3); ar=nnz(lab==1)*p.dx*p.dy;
assert(abs(ar-0.2435)<1e-10); row.FinalAreaRelativeErrorPct=100*fin.AreaError(1)/ar;
row.MeanTJAngleMAE=mean(pos.TJAngleMAE(valid)); row.MeanTJPositionError=mean(pos.TJPositionError(valid));
row.ValidTJCount=nnz(valid);
end

function net=makeNet(c,normed)
lay=featureInputLayer(3,'Normalization','none');
for j=1:c.hiddenLayers
    lay=[lay;fullyConnectedLayer(c.width);functionLayer(@(x)x.*sigmoid(x),'Formattable',true)];
end
lay=[lay;fullyConnectedLayer(3)];
if normed, lay=[lay;softmaxLayer]; else, lay=[lay;sigmoidLayer]; end
net=dlnetwork(lay);
end
function z=randInterior(n)
z=single([2*rand(2,n)-1;rand(1,n)]);
end
function z=randIC(n)
z=single([2*rand(2,n)-1;zeros(1,n)]);
end
function z=interfacePoints(n,p)
% Analytic, static IC-based interface bands: circular boundary and exterior vertical boundary.
% Fixed 50/50 mixture, no FDM target data in sampling or loss.
nc=round(n/2); nv=n-nc; w=2*p.delta;
a=2*pi*rand(1,nc); r=p.radius0+w*(2*rand(1,nc)-1);
y=(p.radius0+(1-p.radius0)*rand(1,nv)).*(2*(rand(1,nv)>0.5)-1);
z=single([r.*cos(a),w*(2*rand(1,nv)-1);r.*sin(a),y;rand(1,n)]);
end
function [z,nx,ny]=boundaryPoints(n)
assert(mod(n,4)==0); m=n/4; s=2*rand(1,n)-1; t=rand(1,n);
z=single([-ones(1,m),ones(1,m),s(2*m+1:end);s(1:2*m),-ones(1,m),ones(1,m);t]);
nx=single([-ones(1,m),ones(1,m),zeros(1,2*m)]); ny=single([zeros(1,2*m),-ones(1,m),ones(1,m)]);
% For single output validation, derive normals again from ordered sides.
end
function u=initialField(z,p)
x=double(z(1,:)); y=double(z(2,:));
a=0.5*(1+tanh((p.radius0-sqrt(x.^2+y.^2+1e-12))/p.delta)); q=0.5*(1-tanh(x/p.delta));
u=single([a;q.*(1-a);(1-q).*(1-a)]);
end
function d=toDL(z), d=dlarray(gpuArray(single(z)),'CB'); end
function a=scalar(x), a=double(gather(extractdata(x))); end
function [loss,g]=warmLoss(net,z,u)
loss=mean((forward(net,z)-u).^2,'all'); g=dlgradient(loss,net.Learnables);
end
function R=residual(net,z,p,normed)
% Use separate coordinate variables (as verified in A05.2).
X=z(1,:); Y=z(2,:); T=z(3,:);
eta=forward(net,[X;Y;T]);
for i=1:3
    [ex,ey,et]=dlgradient(sum(eta(i,:),'all'),X,Y,T,'EnableHigherDerivatives',true,'RetainData',true);
    exx=dlgradient(sum(ex,'all'),X,'EnableHigherDerivatives',true,'RetainData',true);
    eyy=dlgradient(sum(ey,'all'),Y,'EnableHigherDerivatives',true,'RetainData',true);
    if i==1, lap=exx+eyy; etime=et; else, lap=[lap;exx+eyy]; etime=[etime;et]; end
end
Q=p.A*eta-p.B*eta.^3-2*eta.*(sum(eta.^2,1)-eta.^2);
G=(p.L/p.alpha_t)*(Q+p.kappa*lap);
if normed, G=G-eta.*sum(G,1); end
R=etime/p.T-G;
end
function D=boundaryResidual(net,z,nx,ny)
X=z(1,:); Y=z(2,:); T=z(3,:); eta=forward(net,[X;Y;T]);
for i=1:3
    [ex,ey]=dlgradient(sum(eta(i,:),'all'),X,Y,'EnableHigherDerivatives',true,'RetainData',true);
    d=ex.*nx+ey.*ny;
    if i==1, D=d; else, D=[D;d]; end
end
end
function [loss,g,lp,li,lb]=physicsLoss(net,z,z0,u0,zb,nx,ny,p,normed,c)
R=residual(net,z,p,normed); D=boundaryResidual(net,zb,nx,ny);
lp=mean((p.alpha_t*R).^2,'all'); li=mean((forward(net,z0)-u0).^2,'all'); lb=mean(D.^2,'all');
loss=lp+c.wIC*li+c.wBC*lb; g=dlgradient(loss,net.Learnables);
end
function g=clip(g)
ss=0; for j=1:height(g), ss=ss+scalar(sum(g.Value{j}.^2,'all')); end
assert(isfinite(ss),'Nonfinite gradient'); scale=min(1,5/max(sqrt(ss),eps));
for j=1:height(g), g.Value{j}=g.Value{j}*scale; end
end
function P=predictCPU(net,z)
P=double(extractdata(predict(net,dlarray(single(z),'CB'))));
end
function [r,part,lo,hi,sn]=gridMetrics(net,x,y,times,ref,Tfinal)
[X,Y]=meshgrid(x,y); xy=single([X(:)';Y(:)']); r=zeros(numel(times),1); part=0; lo=inf; hi=-inf; sn=cell(numel(times),1);
for j=1:numel(times)
    pp=zeros(3,size(xy,2));
    for a=1:4096:size(xy,2)
        id=a:min(a+4095,size(xy,2)); pp(:,id)=predictCPU(net,[xy(:,id);repmat(single(times(j)/Tfinal),1,numel(id))]);
    end
    E=permute(reshape(pp,[3 numel(y) numel(x)]),[2 3 1]); sn{j}=E;
    r(j)=sqrt(mean((E-double(ref{j})).^2,'all')); part=max(part,max(abs(sum(E,3)-1),[],'all')); lo=min(lo,min(E(:))); hi=max(hi,max(E(:)));
end
end
function [ru,ri,bc]=validate(net,V,VI,VB,p,normed)
ru=evalPDE(net,V,p,normed); ri=evalPDE(net,VI,p,normed);
n=size(VB,2)/4; nx=single([-ones(1,n),ones(1,n),zeros(1,2*n)]); ny=single([zeros(1,2*n),-ones(1,n),ones(1,n)]);
D=dlfeval(@boundaryResidual,net,toDL(VB),toDL(nx),toDL(ny)); bc=sqrt(scalar(mean(D.^2,'all')));
end
function r=evalPDE(net,z,p,normed)
s=0;
for a=1:512:size(z,2)
    id=a:min(a+511,size(z,2)); R=dlfeval(@residual,net,toDL(z(:,id)),p,normed); s=s+scalar(sum(R.^2,'all'));
end
r=sqrt(s/(3*size(z,2)));
end

function z=staticTJ(n,p)
% Uniform disk area, centred on the analytical IC equal-phase junctions.
y0=p.radius0+p.delta*atanh(1/3); side=2*(rand(1,n)>.5)-1;
a=2*pi*rand(1,n); r=.08*sqrt(rand(1,n));
z=single([r.*cos(a);side*y0+r.*sin(a);rand(1,n)]);
end
function [pool,wi,wt]=adaptivePool(net,c)
% Independent space-time candidate pool, no FDM or residual targets.
n=c.candidatesPerBin; pool=zeros(3,n*c.timeBins,'single');
for b=1:c.timeBins
 id=(b-1)*n+(1:n); pool(:,id)=randInterior(n); pool(3,id)=(b-1+pool(3,id))/c.timeBins;
end
wi=zeros(1,size(pool,2)); wt=wi;
for k=1:4096:size(pool,2)
 id=k:min(k+4095,size(pool,2)); E=double(gather(extractdata(predict(net,toDL(pool(:,id))))));
 Q=sort(E,1,'descend'); wi(id)=max(0,1-Q(1,:)+Q(2,:)).^4;
 wt(id)=max(0,27*prod(E,1)).^2;
end
assert(all(isfinite(wi))&&all(isfinite(wt)));
end
function [ii,jj]=drawAdaptive(wi,wt,c,ni,nt)
% Weighted sampling without replacement using exponential race keys.
% Equal allocation across time bins (up to integer rounding).
ii=[]; jj=[]; n=c.candidatesPerBin;
for b=1:c.timeBins
 ids=(b-1)*n+(1:n); a=floor(ni/c.timeBins)+(b<=mod(ni,c.timeBins)); d=floor(nt/c.timeBins)+(b<=mod(nt,c.timeBins));
 key=-log(max(rand(1,n),realmin))./max(wi(ids),1e-8); [~,ord]=mink(key,a); ii=[ii ids(ord)];
 key=-log(max(rand(1,n),realmin))./max(wt(ids),1e-8); key(ord)=inf; [~,ord]=mink(key,d); jj=[jj ids(ord)];
end
end
function M=physicalDiagnostics(tag,sn,refs,x,y,times,p)
M=table();
for k=1:numel(times)
 P=double(sn{k}); E=double(refs{k}); D=P-E; q=sort(E,3,'descend'); mask=repmat(q(:,:,2)>=.1,1,1,3);
 [~,lab]=max(P,[],3); [~,lr]=max(E,[],3); area=nnz(lab==1)*p.dx*p.dy; ar=nnz(lr==1)*p.dx*p.dy;
 for side=[-1 1]
  [xr,yr,qr]=junction(E,x,y,side,0,side*p.radius0,.25); [xc,yc,qc]=junction(P,x,y,side,0,side*p.radius0,.25);
  ra=sectors(E,x,y,xr,yr,.06); pa=sectors(P,x,y,xc,yc,.06);
  valid=qr<.015&&qc<.015&&all(isfinite(ra))&&all(isfinite(pa)); ae=NaN; pe=NaN;
  if valid, ae=mean(abs(pa-ra)); pe=hypot(xc-xr,yc-yr); end
  M=[M;table(tag,times(k),side,sqrt(mean(D.^2,'all')),sqrt(mean(D(mask).^2)),area,abs(area-ar),energy(P,p),energy(E,p),max(abs(sum(P,3)-1),[],'all'),xc,yc,xr,yr,ae,pe,valid,'VariableNames',{'Model','Time','Side','RMSE','InterfaceRMSE','Area','AreaError','Energy','RefEnergy','PartitionMax','TJx','TJy','RefTJx','RefTJy','TJAngleMAE','TJPositionError','Valid'})];
 end
end
end
function v=energy(E,p)
 b=-p.A/2*sum(E.^2,3)+p.B/4*sum(E.^4,3); for i=1:3, for j=i+1:3, b=b+E(:,:,i).^2.*E(:,:,j).^2; end, end
 v=p.dx*p.dy*(sum(b,'all')+p.kappa/2*(sum((diff(E,1,2)/p.dx).^2,'all')+sum((diff(E,1,1)/p.dy).^2,'all')));
end
function [xc,yc,q]=junction(E,x,y,side,x0,y0,band)
 [X,Y]=meshgrid(x,y); err=(E(:,:,1)-E(:,:,2)).^2+(E(:,:,1)-E(:,:,3)).^2;
 allowed=side*Y>0 & hypot(X-x0,Y-y0)<=band; err(~allowed)=inf; [~,ind]=min(err(:));
 start=[X(ind),Y(ind)];
 F=cell(1,3); for i=1:3, F{i}=griddedInterpolant({y,x},E(:,:,i),'linear','none'); end
 obj=@(z) cost(z,F,side,x0,y0,band);
 z=fminsearch(obj,start,optimset('Display','off','TolX',1e-9,'TolFun',1e-13)); xc=z(1); yc=z(2); q=sqrt(obj(z));
end
function v=cost(z,F,side,x0,y0,band)
 if side*z(2)<=0 || hypot(z(1)-x0,z(2)-y0)>band, v=1e3; return; end
 a=F{1}(z(2),z(1)); b=F{2}(z(2),z(1)); c=F{3}(z(2),z(1)); v=(a-b)^2+(a-c)^2; if ~isfinite(v), v=1e3; end
end
function ang=sectors(E,x,y,xc,yc,r)
 % Each phase must occupy exactly one contiguous sector on the circle.
 % Refine crossings via interpolation of the two competing order parameters.
 n=1440; th=(0:n-1)'*2*pi/n; V=zeros(n,3); ang=nan(1,3);
 for i=1:3, V(:,i)=interp2(x,y,E(:,:,i),xc+r*cos(th),yc+r*sin(th),'linear'); end
 if any(~isfinite(V),'all'), return; end
 [~,lab]=max(V,[],2); nxt=[2:n 1]'; ix=find(lab~=lab(nxt)); if numel(ix)~=3||numel(unique(lab))~=3, return; end
 cross=zeros(3,1); after=zeros(3,1);
 for k=1:3
  i=ix(k); j=nxt(i); a=lab(i); b=lab(j); d0=V(i,a)-V(i,b); d1=V(j,a)-V(j,b); w=d0/(d0-d1); if ~isfinite(w), return; end
  cross(k)=th(i)+w*2*pi/n; after(k)=b;
 end
 for k=1:3, ang(after(k))=mod(cross(mod(k,3)+1)-cross(k),2*pi)*180/pi; end
end
