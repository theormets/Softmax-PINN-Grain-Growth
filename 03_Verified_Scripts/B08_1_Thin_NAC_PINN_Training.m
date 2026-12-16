%% B08.1: thin-interface NAC, matched U/I pilot; normalized time input
% Default pilot. Set B08Mode='full' in Command Window for fresh full training.
% Original files are read only. Checkpoints contain CPU networks (not exact-resume state).
if ~exist('B08Mode','var'), B08Mode='pilot'; end
assert(any(strcmp(B08Mode,{'pilot','full'})),'Use pilot or full');
work=fileparts(fileparts(mfilename('fullpath')));
refdir=fullfile(work,'04_Additional_Experiments','B07_3_Thin_Interface_FDM','20261204_080152_690');
if ~exist('B08T','var'), B08T=5; end
assert(ismember(B08T,[5 10 20]),'Use B08T=5, 10 or 20');
assert(canUseGPU,'GPU is required for this training script');
assert(isfile(fullfile(work,'04_Additional_Experiments','B07_5_Thin_Interface_Convergence','20261204_095450_635','B07_5_Convergence.csv')),'Missing verified B07.5 convergence CSV');
if strcmp(B08Mode,'pilot'), nw=1000; ne=500; folder='B08_1_Thin_NAC_Pilot'; else, nw=1000; ne=4000; folder='B08_Thin_NAC_Full'; end
cfg=struct('mode',B08Mode,'lrDecayFactor',0.5,'seed',2026,'warmup',nw,'epochs',ne,'batchF',4096,'batchIC',4096,'batchBC',512,'interfaceFraction',0.6,'wIC',100,'wBC',10,'lr',1e-3,'checkpointEvery',100,'hiddenLayers',9,'width',40,'T',B08T);
out=fullfile(work,'04_Additional_Experiments',folder,['run_' datestr(now,'yyyymmdd_HHMMSS')]); mkdir(out);
diary(fullfile(out,'B08_1_Report.txt')); diary on; clean=onCleanup(@() diary('off'));
fprintf('B08_1 %s | %s | %s\n',B08Mode,version,out); disp(cfg); disp(gpuDevice);
S=load(fullfile(refdir,'NAC_Extended.mat'),'p','x','y','result','times'); p=S.p; x=S.x; y=S.y; p.T=cfg.T;
assert(p.L==5 && p.alpha_t==1 && abs(p.kappa-0.0004)<1e-12 && abs(p.delta-0.04)<1e-12,'Incorrect reference parameters');
times=(0:1:cfg.T)'; idx=zeros(size(times));
for j=1:numel(times), [d,idx(j)]=min(abs(S.times-times(j))); assert(d<1e-8,'Missing reference time'); end
refs=S.result.snapshots(idx); clear S;
% Network input time is tau=t/T, all validation coordinates use tau.
% Independent common uniform and interface validation coordinates, not training pools.
rng(cfg.seed+99,'twister'); V=randInterior(6000); VI=interfacePoints(3000,p); VB=boundaryPoints(1600); VIC=randIC(10000);
save(fullfile(out,'Configuration.mat'),'cfg','p','V','VI','VB','VIC','times');
summary=table();
for form=1:1
    normalized=true; eq="NAC";
    % Exact shared initialization AND shared IC warmup within each U/I pair.
    rng(cfg.seed,'twister'); net=makeNet(cfg,normalized); net=dlupdate(@gpuArray,net); m=[]; v=[];
    warmHistory=zeros(nw,1);
    for k=1:nw
        z=randIC(cfg.batchIC); target=initialField(z,p);
        [loss,g]=dlfeval(@warmLoss,net,toDL(z),toDL(target));
        val=scalar(loss); assert(isfinite(val),'Nonfinite warmup');
        [net,m,v]=adamupdate(net,clip(g),m,v,k,cfg.lr); warmHistory(k)=val;
        if k==1||mod(k,100)==0, fprintf('%s warmup %d/%d IC MSE %.6e\n',eq,k,nw,val); end
    end
    warmNet=net; cpuNet=dlupdate(@gather,warmNet);
    save(fullfile(out,char(eq+"_SharedWarmup.mat")),'cpuNet','warmHistory','cfg','p');
    for sampler=1:2
        if sampler==1, tag=eq+"_U"; frac=0; else, tag=eq+"_I"; frac=cfg.interfaceFraction; end
        % Reset optimizer for both samplers; shared warmup weights.
        net=warmNet; m=[]; v=[]; hist=zeros(ne,4); rng(cfg.seed+1,'twister');
        fprintf('\n=== %s ===\n',tag); timer=tic;
        for k=1:ne
            % Generate identical candidate draws for both samplers; select subset for I.
            zu=randInterior(cfg.batchF); zi=interfacePoints(cfg.batchF,p);
            ni=round(frac*cfg.batchF); z=[zu(:,1:cfg.batchF-ni),zi(:,1:ni)];
            z0=randIC(cfg.batchIC); u0=initialField(z0,p); [zb,nx,ny]=boundaryPoints(cfg.batchBC);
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
        summary=[summary;row]; disp(row);
        save(fullfile(out,char(tag+"_Final.mat")),'cpuNet','hist','warmHistory','cfg','p','x','y','times','snaps','rmse','row','-v7.3');
        writetable(summary,fullfile(out,'B08_1_Summary.csv'));
    end
end
fprintf('\nB08_1 %s COMPLETE: %s\n',B08Mode,out); disp(summary); diary off; clear clean;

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
