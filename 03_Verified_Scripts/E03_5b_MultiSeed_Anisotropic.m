function E03_5b_MultiSeed_Anisotropic
% Verified E03.3 reference; E01 training loop and original circular sampling.
work=fileparts(fileparts(mfilename('fullpath'))); base=fullfile(work,'04_Additional_Experiments','E03_Anisotropic_GB');
source=fullfile(base,'E03_3_20261211_154718_478');
assert(canUseGPU,'GPU unavailable: recover NVIDIA driver before running'); disp(gpuDevice);
S=load(fullfile(source,'NAC_Anisotropic_Reference.mat')); p=S.p; refs=S.refs; x=S.x; y=S.y; times=S.times; F=S.F;
assert(p.epsilon==.04 && p.rho==.001 && p.T==5 && p.kappa==.0004 && numel(x)==201 && isequal(times(:),(0:5)'));
C=readtable(fullfile(source,'E03_3_Convergence.csv')); assert(all(C.SpatialFine(2:end)<C.SpatialCoarse(2:end)) && all(C.SignalToFineDifference(2:end)>10));
assert(all(F.Area>0) && all(F.PartitionMax<1e-8));
prior=fullfile(base,'E03_4_5_20261211_190424_940');
P=load(fullfile(prior,'Source.mat'),'source','p','cfg');
D=load(fullfile(prior,'DerivativeChecks.mat'),'errs');
K=load(fullfile(prior,'seed_2026','Configuration.mat'));
assert(strcmp(P.source,source) && isequaln(P.p,p) && isequaln(K.p,p) && isequaln(K.cfg,P.cfg));
assert(all(isfinite(D.errs)) && all(D.errs<1e-8) && isequal(K.times(:),times(:)));
cfg=K.cfg; nw=cfg.warmup; ne=cfg.epochs; seeds=[2027 2028];
assert(cfg.seed==2026 && nw==1000 && ne==4000 && cfg.batchF==4096 && cfg.batchIC==4096 && cfg.batchBC==512 && cfg.checkpointEvery==100);
V=K.V; VI=K.VI; VB=K.VB; VIC=K.VIC;
assert(isequal(size(V),[3 6000]) && isequal(size(VI),[3 3000]) && isequal(size(VB),[3 1600]) && isequal(size(VIC),[3 10000]));
oldRows=readtable(fullfile(prior,'E03_5_IndividualSeeds.csv'),'TextType','string');
oldPhysical=readtable(fullfile(prior,'E03_5_AllPhysical.csv'),'TextType','string');
assert(height(oldRows)==3 && all(oldRows.Seed==2026) && height(oldPhysical)==36 && all(oldPhysical.Seed==2026));
assert(isequal(sort(string(oldRows.Model)),sort(["NAC_U";"NAC_I";"NAC_ITJ"])));
for tag=["NAC_U","NAC_I","NAC_ITJ"]
    assert(isfile(fullfile(prior,'seed_2026',char(tag+"_Final.mat"))));
    for epoch=100:100:4000
        assert(isfile(fullfile(prior,'seed_2026',sprintf('%s_epoch_%05d.mat',tag,epoch))),'Missing seed-2026 checkpoint');
    end
end
rootOut=fullfile(base,['E03_5b_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(rootOut)); mkdir(rootOut); diary(fullfile(rootOut,'E03_5b_Report.txt')); cleanup=onCleanup(@()diary('off'));
fprintf('Reusing reference and fixed validation points. Seed 2026 preserved at %s\n',prior);
save(fullfile(rootOut,'Source.mat'),'source','prior','p','cfg','seeds');
copyfile(fullfile(prior,'DerivativeChecks.mat'),rootOut);
copyfile(fullfile(prior,'E03_5_Illustrative_Collocation.mat'),rootOut);
allRows=table(); allPhysical=table();
for seed=seeds
    cfg=K.cfg; cfg.seed=seed; normalized=true; eq="NAC-Ani";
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
    % Pilot uses a disposable network and independent RNG.
    state=rng; rng(4305); pilot=warmNet; pm=[]; pv=[]; pt=tic;
    for k=1:12
      z=randInterior(cfg.batchF); z0=randIC(cfg.batchIC); [zb,nx,ny]=boundaryPoints(cfg.batchBC);
      [l,g]=dlfeval(@physicsLoss,pilot,toDL(z),toDL(z0),toDL(initialField(z0,p)),toDL(zb),toDL(nx),toDL(ny),p,true,cfg);
      assert(isfinite(scalar(l))); [pilot,pm,pv]=adamupdate(pilot,clip(g),pm,pv,k,cfg.lr);
    end
    wait(gpuDevice); pilotSeconds=toc(pt)/12; fprintf("Pilot seconds/update %.4f; projected 3-model hours %.3f\n",pilotSeconds,12000*pilotSeconds/3600); save(fullfile(out,"Pilot.mat"),"pilotSeconds"); clear pilot pm pv; rng(state);

    for sampler=1:3
        tags=["NAC_U","NAC_I","NAC_ITJ"]; tag=tags(sampler);
        frac=cfg.interfaceFraction; if sampler==1, frac=0; end
        cfg.sampleCounts=[4096 0 0];
        if sampler==2, cfg.sampleCounts=[1638 2458 0]; elseif sampler==3, cfg.sampleCounts=[1638 1639 819]; end

        % Reset optimizer for both samplers; shared warmup weights.
        net=warmNet; m=[]; v=[]; hist=zeros(ne,4); rng(cfg.seed+1,'twister');
        fprintf('\n=== %s ===\n',tag); timer=tic;
        for k=1:ne
            % Generate identical candidate draws for both samplers; select subset for I.
            zu=randInterior(cfg.batchF); zi=interfacePoints(cfg.batchF,p);
            % Preserve original IC/BC random sequence. Extra sampling has separate RNG state.
            z0=randIC(cfg.batchIC); u0=initialField(z0,p); [zb,nx,ny]=boundaryPoints(cfg.batchBC);
            oldState=rng; rng(cfg.seed+10000+k,'twister');
            nU=1638; nTJ=819;
            if sampler==1
                z=zu;
            elseif sampler==2
                ni=round(frac*cfg.batchF); z=[zu(:,1:cfg.batchF-ni),zi(:,1:ni)];
            else
                z=[zu(:,1:nU),zi(:,1:1229),zi(:,2049:2458),staticTJ(nTJ,p)];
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
        dev=gpuDevice; wait(dev); trainingSeconds=toc(timer);
        % Evaluate the final network, not merely its training loss.
        cpuNet=dlupdate(@gather,net);
        [rmse,part,minEta,maxEta,snaps]=gridMetrics(cpuNet,x,y,times,refs,p.T);
        ic=sqrt(mean((predictCPU(cpuNet,VIC)-double(initialField(VIC,p))).^2,'all'));
        [resU,resI,bc]=validate(net,V,VI,VB,p,normalized);
        assert(part<1e-6 && all(isfinite(rmse)),"Invalid prediction");
        row=table(tag,normalized,frac,ic,resU,resI,bc,mean(rmse(2:end)),rmse(end),part,minEta,maxEta,trainingSeconds, ...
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
        assert(all(isfinite([resU resI bc ic])) && minEta>=-1e-7 && maxEta<=1+1e-7,'Invalid final residual or phase bounds');
        row.UniformCount=cfg.sampleCounts(1); row.InterfaceCount=cfg.sampleCounts(2); row.TJCount=cfg.sampleCounts(3);
        summary=[summary;row]; disp(row);
        save(fullfile(out,char(tag+"_Final.mat")),'cpuNet','hist','warmHistory','cfg','p','x','y','times','snaps','rmse','row','-v7.3');
        writetable(summary,fullfile(out,'E03_5_Summary.csv'));
        allRows=[allRows;aggregateRow(row,diag,seed,refs{end},p)];
        diag.Seed=repmat(seed,height(diag),1); allPhysical=[allPhysical;diag];
        writetable(allRows,fullfile(rootOut,'E03_5_IndividualSeeds.csv'));
        writetable(allPhysical,fullfile(rootOut,'E03_5_AllPhysical.csv'));
    end
end
assert(height(allRows)==3*numel(seeds));
fit=polyfit(times,F.Area/pi,1); allRows.RefR2Slope=repmat(fit(1),height(allRows),1); allRows.R2SlopeErrorPct=100*abs(allRows.R2Slope-fit(1))/abs(fit(1));
writetable(allRows,fullfile(rootOut,'E03_5_IndividualSeeds.csv')); disp(allRows);
% Consolidate only after all six new networks finish.
oldRows.Normalized=logical(oldRows.Normalized); oldRows.PrematureAreaLoss=logical(oldRows.PrematureAreaLoss); oldPhysical.Valid=logical(oldPhysical.Valid);
all9=[oldRows;allRows]; physical9=[oldPhysical;allPhysical];
assert(height(all9)==9 && height(physical9)==108);
assert(height(unique(all9(:,{'Seed','Model'})))==9);
writetable(all9,fullfile(rootOut,'E03_5_All9_IndividualSeeds.csv'));
writetable(physical9,fullfile(rootOut,'E03_5_All9_Physical.csv'));
G9=groupsummary(all9,'Model',{'mean','std'},{'FinalRMSE','FinalInterfaceRMSE','FinalAreaRelativeErrorPct','R2SlopeErrorPct','MeanTJAngleMAE','MeanTJPositionError','ValidTJCount'});
writetable(G9,fullfile(rootOut,'E03_5_All9_MeanStd.csv')); disp(G9);
for seed=seeds
 out=fullfile(rootOut,sprintf('seed_%d',seed));
 fig=figure('Visible','off','Color','w','Position',[100 100 1100 1050]); tiledlayout(4,4,'TileSpacing','compact','Padding','compact');
 tags=["FDM","NAC_U","NAC_I","NAC_ITJ"];
 for i=1:4
  if i==1, sn=refs; else, B=load(fullfile(out,char(tags(i)+"_Final.mat")),'snaps'); sn=B.snaps; end
  for t=[0 1 3 5]
   nexttile; [~,lab]=max(sn{t+1},[],3); imagesc(x,y,lab); axis image xy; clim([1 3]); colormap(gca,[.91 .70 .40;.57 .73 .82;.66 .80 .65]); set(gca,'XTick',[-1 0 1],'YTick',[-1 0 1],'FontName','Times New Roman','FontSize',11,'FontWeight','bold');
   if i==1,title(sprintf('t = %g',t));end; if t==0,ylabel(strrep(char(tags(i)),'_','-'));end
  end
 end
 exportgraphics(fig,fullfile(out,'E03_5_Microstructure.png'),'Resolution',600); close(fig);
end
% Optional cross-physics comparison must not block overnight training.
try
% Evaluate old isotropic networks for the two new matched seeds, without retraining.
I=readtable(fullfile(work,'05_Results','B10_1_Final_Inventory','20261205_151456_064','Model_Inventory.csv'),'TextType','string');
Btab=readtable(fullfile(prior,'Isotropic_PINN_on_Anisotropic_Reference.csv'),'TextType','string');
Bphys=readtable(fullfile(prior,'Isotropic_Baseline_Physical.csv'),'TextType','string');
Bphys.Seed=repmat(2026,height(Bphys),1); Bphys.Valid=logical(Bphys.Valid); Btab.PrematureAreaLoss=logical(Btab.PrematureAreaLoss);
fit=polyfit(times,F.Area/pi,1);
for seed=seeds
 for tag=["NAC_U","NAC_I","NAC_ITJ"]
    ix=I.Model==tag&I.Horizon==5&I.Seed==seed; assert(nnz(ix)==1); B=load(I.FinalPath(ix),'cpuNet','times'); assert(isequal(B.times(:),times(:)));
    [rr,~,~,~,ss]=gridMetrics(dlupdate(@gather,B.cpuNet),x,y,times,refs,p.T);
    dd=physicalDiagnostics(tag,ss,refs,x,y,times,p); row=table(tag,rr(end),'VariableNames',{'Model','FinalRMSE'}); row=aggregateRow(row,dd,seed,refs{end},p);
    row.R2SlopeErrorPct=100*abs(row.R2Slope-fit(1))/abs(fit(1)); Btab=[Btab;row]; dd.Seed=repmat(seed,height(dd),1); Bphys=[Bphys;dd];
 end
end
writetable(Btab,fullfile(rootOut,'Isotropic_PINN_on_Anisotropic_Reference_All9.csv')); writetable(Bphys,fullfile(rootOut,'Isotropic_Baseline_Physical_All9.csv'));
catch ME
 fprintf(2,'Cross-physics baseline pending: %s\n',ME.message);
end
fprintf('E03.5b COMPLETE: %s\n',rootOut);
end

function row=aggregateRow(row,M,seed,ref,p)
row.Seed=seed; pos=M(M.Time>0,:); fin=M(M.Time==max(M.Time),:); valid=pos.Valid;
row.FinalInterfaceRMSE=fin.InterfaceRMSE(1);
% Anisotropic circular reference dominant-phase area at final time.
[~,lab]=max(ref,[],3); ar=nnz(lab==1)*p.dx*p.dy;
assert(ar>0); row.FinalAreaRelativeErrorPct=100*fin.AreaError(1)/ar;
row.MeanTJAngleMAE=mean(pos.TJAngleMAE(valid)); row.MeanTJPositionError=mean(pos.TJPositionError(valid));
row.ValidTJCount=nnz(valid); row.ExpectedTJCount=height(pos);
[~,ia]=unique(M.Time); fit=polyfit(M.Time(ia),M.Area(ia)/pi,1);
row.R2Slope=fit(1); row.PrematureAreaLoss=any(M.Area==0);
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
    [jx,jy]=flux(ex,ey,p.epsilon,p.kappa,p.rho);
    exx=dlgradient(sum(jx,'all'),X,'EnableHigherDerivatives',true,'RetainData',true);
    eyy=dlgradient(sum(jy,'all'),Y,'EnableHigherDerivatives',true,'RetainData',true);
    if i==1, lap=exx+eyy; etime=et; else, lap=[lap;exx+eyy]; etime=[etime;et]; end
end
Q=p.A*eta-p.B*eta.^3-2*eta.*(sum(eta.^2,1)-eta.^2);
G=(p.L/p.alpha_t)*(Q+lap);
if normed, G=G-eta.*sum(G,1); end
R=etime/p.T-G;
end
function D=boundaryResidual(net,z,nx,ny,p)
X=z(1,:); Y=z(2,:); T=z(3,:); eta=forward(net,[X;Y;T]);
for i=1:3
    [ex,ey]=dlgradient(sum(eta(i,:),'all'),X,Y,'EnableHigherDerivatives',true,'RetainData',true);
    [jx,jy]=flux(ex,ey,p.epsilon,p.kappa,p.rho); d=(jx.*nx+jy.*ny)/p.kappa;
    if i==1, D=d; else, D=[D;d]; end
end
end
function [loss,g,lp,li,lb]=physicsLoss(net,z,z0,u0,zb,nx,ny,p,normed,c)
R=residual(net,z,p,normed); D=boundaryResidual(net,zb,nx,ny,p);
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
D=dlfeval(@boundaryResidual,net,toDL(VB),toDL(nx),toDL(ny),p); bc=sqrt(scalar(mean(D.^2,'all')));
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

function M=physicalDiagnostics(tag,sn,refs,x,y,times,p)
M=table();
for k=1:numel(times)
 P=double(sn{k}); E=double(refs{k}); D=P-E; q=sort(E,3,'descend'); mask=repmat(q(:,:,2)>=.1,1,1,3);
 [~,lab]=max(P,[],3); [~,lr]=max(E,[],3); area=nnz(lab==1)*p.dx*p.dy; ar=nnz(lr==1)*p.dx*p.dy;
 for side=[-1 1]
  [xr,yr,qr]=junction(E,x,y,side,0,side*p.b,.25); [xc,yc,qc]=junction(P,x,y,side,0,side*p.b,.25);
  ra=sectors(E,x,y,xr,yr,.06); pa=sectors(P,x,y,xc,yc,.06);
  valid=qr<.015&&qc<.015&&all(isfinite(ra))&&all(isfinite(pa)); ae=NaN; pe=NaN;
  if valid, ae=mean(abs(pa-ra)); pe=hypot(xc-xr,yc-yr); end
  M=[M;table(tag,times(k),side,sqrt(mean(D.^2,'all')),sqrt(mean(D(mask).^2)),area,abs(area-ar),energy(P,p),energy(E,p),max(abs(sum(P,3)-1),[],'all'),xc,yc,xr,yr,pa(1),pa(2),pa(3),ra(1),ra(2),ra(3),ae,pe,valid,'VariableNames',{'Model','Time','Side','RMSE','InterfaceRMSE','Area','AreaError','Energy','RefEnergy','PartitionMax','TJx','TJy','RefTJx','RefTJy','Angle1','Angle2','Angle3','RefAngle1','RefAngle2','RefAngle3','TJAngleMAE','TJPositionError','Valid'})];
 end
end
end
function v=energy(E,p)
b=-p.A/2*sum(E.^2,3)+p.B/4*sum(E.^4,3); for i=1:3, for j=i+1:3, b=b+E(:,:,i).^2.*E(:,:,j).^2; end, end
[~,Eg]=gradOp(E,p.dx,volumes(size(E,1),p.dx),p.epsilon,p.kappa,p.rho); v=Eg+sum(volumes(size(E,1),p.dx).*b,'all');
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
function v=volumes(N,h), w=ones(N,1); w([1 end])=.5; v=w*w'*h^2; end
function [D,E]=gradOp(u,dx,vol,e,k,rho)
% Cell energy is mean of the four corner-gradient energies. Its exact negative
% discrete gradient divided by nodal control volume produces D (natural zero flux).
gx=diff(u,1,2)/dx; gy=diff(u,1,1)/dx;
a=gx(1:end-1,:,:); b=gx(2:end,:,:); c=gy(:,1:end-1,:); d=gy(:,2:end,:);
[ax,cy,Eac]=flux(a,c,e,k,rho); [bx,dy,Ebd]=flux(b,d,e,k,rho);
[ax2,dy2,Ead]=flux(a,d,e,k,rho); [bx2,cy2,Ebc]=flux(b,c,e,k,rho);
fx=zeros(size(gx),'like',u); fy=zeros(size(gy),'like',u);
fx(1:end-1,:,:)=fx(1:end-1,:,:)+(ax+ax2)/4; fx(2:end,:,:)=fx(2:end,:,:)+(bx+bx2)/4;
fy(:,1:end-1,:)=fy(:,1:end-1,:)+(cy+cy2)/4; fy(:,2:end,:)=fy(:,2:end,:)+(dy+dy2)/4;
D=zeros(size(u),'like',u); D(:,1:end-1,:)=D(:,1:end-1,:)+dx*fx; D(:,2:end,:)=D(:,2:end,:)-dx*fx;
D(1:end-1,:,:)=D(1:end-1,:,:)+dx*fy; D(2:end,:,:)=D(2:end,:,:)-dx*fy; D=D./vol;
if nargout>1, E=dx^2/4*sum(Eac+Ebd+Ead+Ebc,'all'); end
end
function [jx,jy,F]=flux(x,y,e,k,rho)
s=x.^2+y.^2; if e==0, jx=k*x; jy=k*y; F=k/2*s; return; end
% Algebraically equivalent normalized form; avoids powers of tiny denominators.
d=s+rho^2; root=sqrt(d); u=x./root; v=y./root;
H=u.^4-6*u.^2.*v.^2+v.^4; a=1+e*H;
ax=e*(4*u.^3-12*u.*v.^2-4*H.*u)./root;
ay=e*(4*v.^3-12*v.*u.^2-4*H.*v)./root;
jx=k*(a.^2.*x+s.*a.*ax); jy=k*(a.^2.*y+s.*a.*ay); F=k/2*s.*a.^2;
end

function D=manufactured(z,p)
X=z(1,:); Y=z(2,:); u=sin(X).*cos(Y)+.1*X.^2;
[ex,ey]=dlgradient(sum(u,'all'),X,Y,'EnableHigherDerivatives',true,'RetainData',true);
[jx,jy]=flux(ex,ey,p.epsilon,p.kappa,p.rho);
D=dlgradient(sum(jx,'all'),X,'EnableHigherDerivatives',true,'RetainData',true)+dlgradient(sum(jy,'all'),Y,'EnableHigherDerivatives',true,'RetainData',true);
end
function [jx,jy]=manufacturedFlux(z,p)
X=z(1,:); Y=z(2,:); ex=cos(X).*cos(Y)+.2*X; ey=-sin(X).*sin(Y);
s=ex.^2+ey.^2; d=s+p.rho^2; H=ex.^4-6*ex.^2.*ey.^2+ey.^4; a=1+p.epsilon*H./d.^2;
ax=p.epsilon*((4*ex.^3-12*ex.*ey.^2)./d.^2-4*H.*ex./d.^3);
ay=p.epsilon*((4*ey.^3-12*ey.*ex.^2)./d.^2-4*H.*ey./d.^3);
jx=p.kappa*(a.^2.*ex+s.*a.*ax); jy=p.kappa*(a.^2.*ey+s.*a.*ay);
end
