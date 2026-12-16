function E01_2_MultiSeed_Elliptical
% E01: controlled additional geometry; no reference snapshots used in training.
% Save in 03_Verified_Scripts. Run with MATLAB R2025a and GPU.
% Source: B09_1 training and diagnostics, B07_3 NAC FDM stencil.
seeds=[2027 2028]; % Only new seeds; preserve the completed seed 2026.
work=fileparts(fileparts(mfilename('fullpath')));
assert(isfolder(fullfile(work,'04_Additional_Experiments')),'Incorrect script location');
assert(canUseGPU,'GPU required');
rootOut=fullfile(work,'04_Additional_Experiments','E01_Elliptical_Benchmark',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(rootOut)); mkdir(rootOut);
diary(fullfile(rootOut,'E01_Report.txt')); cleanup=onCleanup(@()diary('off'));
sourceDir=fullfile(work,'04_Additional_Experiments','E01_Elliptical_Benchmark','20261206_130942_125');
assert(isfolder(sourceDir),'Original E01 result folder missing');
R=load(fullfile(sourceDir,'NAC_Ellipse_Reference.mat'),'refs','p','x','y','times','F');
p=R.p; refs=R.refs; x=R.x; y=R.y; times=R.times; F=R.F;
S=load(fullfile(sourceDir,'seed_2026','Configuration.mat'));
assert(isequaln(S.p,p)&&isequal(S.times,times),'Reference/configuration mismatch');
cfg=S.cfg; nw=cfg.warmup; ne=cfg.epochs;
V=S.V; VI=S.VI; VB=S.VB; VIC=S.VIC;
assert(isequal([p.A p.B p.L p.alpha_t p.kappa p.delta p.a p.b p.dx p.dy p.dt p.T],[1 1 5 1 .0004 .04 .36 .25 .01 .01 1e-4 5]));
assert(isequal(times,(0:5)')&&numel(x)==201&&numel(y)==201&&numel(refs)==6);
assert(isequal([nw ne cfg.batchF cfg.batchIC cfg.batchBC cfg.hiddenLayers cfg.width cfg.checkpointEvery],[1000 4000 4096 4096 512 9 40 100]));
assert(isequal([cfg.wIC cfg.wBC cfg.lr cfg.interfaceFraction cfg.lrDecayFactor],[100 10 .001 .6 .5]));
assert(isequal(size(V),[3 6000])&&isequal(size(VI),[3 3000])&&isequal(size(VB),[3 1600])&&isequal(size(VIC),[3 10000]));
for j=1:numel(refs)
 E=refs{j}; assert(isequal(size(E),[201 201 3])&&all(isfinite(E(:))));
 assert(max(abs(sum(E,3)-1),[],'all')<1e-8&&min(E(:))>=-1e-8&&max(E(:))<=1+1e-8);
 [~,lab]=max(E,[],3); assert(abs(nnz(lab==1)*p.dx*p.dy-F.Area(j))<1e-10);
end
C=readtable(fullfile(sourceDir,'E01_FDM_Convergence.csv'));
assert(isequal(C.Time,times)&&all(F.Area>0));
assert(all(C.SpaceFine(2:end)<C.SpaceCoarse(2:end))&&all(C.TimeFine(2:end)<C.TimeCoarse(2:end))&&max(C.SpaceFine)<.002&&max(C.TimeFine)<1e-5);
oldRows=readtable(fullfile(sourceDir,'E01_IndividualSeeds.csv'),'TextType','string');
assert(height(oldRows)==3&&all(oldRows.Seed==2026)&&all(ismember(["NAC_U","NAC_I","NAC_ITJ"],string(oldRows.Model))));
for tag=["NAC_U","NAC_I","NAC_ITJ"]
 assert(isfile(fullfile(sourceDir,'seed_2026',tag+"_Final.mat")));
 for epoch=100:100:4000
  assert(isfile(fullfile(sourceDir,'seed_2026',sprintf('%s_epoch_%05d.mat',char(tag),epoch))));
 end
end
for f=["NAC_Ellipse_Reference.mat","E01_FDM_Metrics.csv","E01_FDM_Convergence.csv","E01_Illustrative_Collocation.mat"]
 [ok,msg]=copyfile(fullfile(sourceDir,f),fullfile(rootOut,f)); assert(ok,msg);
end
save(fullfile(rootOut,'E01_Source_Provenance.mat'),'sourceDir','seeds');
fprintf('Reusing original E01 FDM and fixed validation points: %s\n',sourceDir);
fprintf('Seed 2026 inventory: 3 final models, 120 checkpoints present.\n');
disp(p); disp(cfg); disp(gpuDevice);
allRows=table(); allPhysical=table();
for seed=seeds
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
        trainingSeconds=toc(timer);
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
        row.UniformCount=cfg.sampleCounts(1); row.InterfaceCount=cfg.sampleCounts(2); row.TJCount=cfg.sampleCounts(3);
        summary=[summary;row]; disp(row);
        save(fullfile(out,char(tag+"_Final.mat")),'cpuNet','hist','warmHistory','cfg','p','x','y','times','snaps','rmse','row','-v7.3');
        writetable(summary,fullfile(out,'E01_Summary.csv'));
        allRows=[allRows;aggregateRow(row,diag,seed,refs{end},p)];
        diag.Seed=repmat(seed,height(diag),1); allPhysical=[allPhysical;diag];
        writetable(allRows,fullfile(rootOut,'E01_IndividualSeeds.csv'));
        writetable(allPhysical,fullfile(rootOut,'E01_AllPhysical.csv'));
    end
end
assert(height(allRows)==3*numel(seeds));
fit=polyfit(times,F.Area/pi,1); allRows.RefR2Slope=repmat(fit(1),height(allRows),1); allRows.R2SlopeErrorPct=100*abs(allRows.R2Slope-fit(1))/abs(fit(1));
writetable(allRows,fullfile(rootOut,'E01_IndividualSeeds.csv')); disp(allRows);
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
 exportgraphics(fig,fullfile(out,'E01_Microstructure.png'),'Resolution',600); close(fig);
end
% Merge only after all six new models finish; original files remain read-only.
newRows=readtable(fullfile(rootOut,'E01_IndividualSeeds.csv'),'TextType','string');
newPhysical=readtable(fullfile(rootOut,'E01_AllPhysical.csv'),'TextType','string');
oldPhysical=readtable(fullfile(sourceDir,'E01_AllPhysical.csv'),'TextType','string');
assert(isequal(oldRows.Properties.VariableNames,newRows.Properties.VariableNames));
assert(isequal(oldPhysical.Properties.VariableNames,newPhysical.Properties.VariableNames));
combined=[oldRows;newRows]; combinedPhysical=[oldPhysical;newPhysical];
assert(height(combined)==9&&height(combinedPhysical)==108);
assert(height(unique(combined(:,{'Seed','Model'})))==9);
writetable(combined,fullfile(rootOut,'E01_All9_IndividualSeeds.csv'));
writetable(combinedPhysical,fullfile(rootOut,'E01_All9_Physical.csv'));
G=groupsummary(combined,'Model',{'mean','std'},{'FinalRMSE','FinalInterfaceRMSE','FinalAreaRelativeErrorPct','R2SlopeErrorPct','MeanTJAngleMAE','MeanTJPositionError','ValidTJCount'});
writetable(G,fullfile(rootOut,'E01_All9_MeanStd.csv')); disp(G);
fprintf('E01 COMPLETE: %s\n',rootOut);
end

function d=ellipseLevel(x,y,p)
% Scaled elliptical radius: zero on ellipse; width varies with orientation.
d=p.radius0*(1-sqrt((x/p.a).^2+(y/p.b).^2+1e-12));
end

function row=aggregateRow(row,M,seed,ref,p)
row.Seed=seed; pos=M(M.Time>0,:); fin=M(M.Time==max(M.Time),:); valid=pos.Valid;
row.FinalInterfaceRMSE=fin.InterfaceRMSE(1);
% Elliptical reference dominant-phase area at final time.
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
% Analytic, static IC-based interface bands: elliptical boundary and exterior vertical boundary.
% Fixed 50/50 mixture, no FDM target data in sampling or loss.
nc=round(n/2); nv=n-nc; w=2*p.delta;
a=2*pi*rand(1,nc); d=w*(2*rand(1,nc)-1);
    X=p.a*cos(a); Y=p.b*sin(a); nx=cos(a)/p.a; ny=sin(a)/p.b; nn=hypot(nx,ny);
y=(p.b+(1-p.b)*rand(1,nv)).*(2*(rand(1,nv)>0.5)-1);
z=single([X+d.*nx./nn,w*(2*rand(1,nv)-1);Y+d.*ny./nn,y;rand(1,n)]);
end
function [z,nx,ny]=boundaryPoints(n)
assert(mod(n,4)==0); m=n/4; s=2*rand(1,n)-1; t=rand(1,n);
z=single([-ones(1,m),ones(1,m),s(2*m+1:end);s(1:2*m),-ones(1,m),ones(1,m);t]);
nx=single([-ones(1,m),ones(1,m),zeros(1,2*m)]); ny=single([zeros(1,2*m),-ones(1,m),ones(1,m)]);
% For single output validation, derive normals again from ordered sides.
end
function u=initialField(z,p)
x=double(z(1,:)); y=double(z(2,:));
a=0.5*(1+tanh(ellipseLevel(x,y,p)/p.delta)); q=0.5*(1-tanh(x/p.delta));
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
y0=p.b*(1+p.delta/p.radius0*atanh(1/3)); side=2*(rand(1,n)>.5)-1;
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
