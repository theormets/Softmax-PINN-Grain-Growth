function E01_3_Independent_Verification
% Read-only audit of training results; no training or FDM integration.
work=fileparts(fileparts(mfilename('fullpath')));
base=fullfile(work,'04_Additional_Experiments','E01_Elliptical_Benchmark');
old=fullfile(base,'20261206_130942_125'); new=fullfile(base,'20261206_201449_647');
out=fullfile(work,'05_Results','E01_Elliptical_Benchmark',['E01_3_Audit_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(isfolder(old)&&isfolder(new),'Missing input directories'); assert(~isfolder(out)); mkdir(out);
diary(fullfile(out,'E01_3_Report.txt')); cleaner=onCleanup(@()diary('off'));
R=load(fullfile(old,'NAC_Ellipse_Reference.mat')); S=load(fullfile(old,'seed_2026','Configuration.mat'));
p=R.p; x=R.x; y=R.y; times=R.times; refs=R.refs;
assert(isequaln(R,load(fullfile(new,'NAC_Ellipse_Reference.mat'))),'Copied reference differs');
assert(isequaln(S.p,p)&&isequal(S.times,times));
assert(canUseGPU,'GPU required for residual re-evaluation');
A=readtable(fullfile(new,'E01_All9_IndividualSeeds.csv'),'TextType','string');
P=readtable(fullfile(new,'E01_All9_Physical.csv'),'TextType','string');
assert(height(A)==9&&height(P)==108&&height(unique(A(:,{'Seed','Model'})))==9);
assert(height(unique(P(:,{'Seed','Model','Time','Side'})))==108);
fit=polyfit(times,R.F.Area/pi,1); refSlope=fit(1);
results=table(); physical=table(); checks=table(); inventory=table();
for seed=2026:2028
 if seed==2026, src=old; else, src=new; end
 sd=fullfile(src,sprintf('seed_%d',seed)); C=load(fullfile(sd,'Configuration.mat'));
 assert(isequaln(C.p,p)&&isequal(C.times,times));
 for key={'V','VI','VB','VIC'}, k=key{1}; assert(isequal(C.(k),S.(k)),'Validation points differ'); end
 assert(C.cfg.seed==seed); W=load(fullfile(sd,'NAC_SharedWarmup.mat'),'warmHistory','cfg');
 assert(W.cfg.seed==seed&&numel(W.warmHistory)==1000&&all(isfinite(W.warmHistory)));
 for tag=["NAC_U","NAC_I","NAC_ITJ"]
  fprintf('\nAuditing seed %d %s\n',seed,tag);
  B=load(fullfile(sd,tag+"_Final.mat"));
  assert(isequaln(B.p,p)&&isequal(B.x,x)&&isequal(B.y,y)&&isequal(B.times,times)&&B.cfg.seed==seed);
  assert(isequal(size(B.hist),[4000 4])&&all(isfinite(B.hist),'all'));
  assert(isequaln(B.warmHistory,W.warmHistory));
  cc=strcmp(tag,"NAC_U")*[4096 0 0]+strcmp(tag,"NAC_I")*[1638 2458 0]+strcmp(tag,"NAC_ITJ")*[1638 1639 819];
  assert(isequal(B.cfg.sampleCounts,cc));
  cfgFields={'warmup','epochs','batchF','batchIC','batchBC','hiddenLayers','width','checkpointEvery','wIC','wBC','lr','lrDecayFactor','T','interfaceFraction','mode'};
  for j=1:numel(cfgFields), k=cfgFields{j}; assert(isequaln(B.cfg.(k),S.cfg.(k))); end
  ncp=0;
  for ep=100:100:4000
   path=fullfile(sd,sprintf('%s_epoch_%05d.mat',char(tag),ep));
   Q=load(path,'epoch','history','cfg','p','normalized');
   assert(Q.epoch==ep&&Q.cfg.seed==seed&&isequaln(Q.p,p)&&Q.normalized&&isequaln(Q.history,B.hist(1:ep,:)));
   w=whos('-file',path,'cpuNet'); assert(~isempty(w)&&strcmp(w.class,'dlnetwork')); ncp=ncp+1;
  end
  Q=load(path,'cpuNet'); assert(isequaln(Q.cpuNet.Learnables,B.cpuNet.Learnables),'Final checkpoint weights differ');
  inventory=[inventory;table(seed,tag,ncp,true,'VariableNames',{'Seed','Model','CheckpointCount','FinalWeightsMatch'})];
  [rmse,part,lo,hi,sn]=gridMetrics(B.cpuNet,x,y,times,refs,p.T);
  md=0; for j=1:numel(times), md=max(md,max(abs(sn{j}-B.snaps{j}),[],'all')); end
  rd=max(abs(rmse-B.rmse));
  ic=sqrt(mean((predictCPU(B.cpuNet,S.VIC)-double(initialField(S.VIC,p))).^2,'all'));
  [ru,ri,bc]=validate(dlupdate(@gpuArray,B.cpuNet),S.V,S.VI,S.VB,p,true);
  D=physicalDiagnostics(tag,sn,refs,x,y,times,p);
  row=B.row; row.IC_RMSE=ic; row.PDE_Uniform_RMSE=ru; row.PDE_Interface_RMSE=ri; row.BC_RMSE=bc; row.MeanPositiveTimeRMSE=mean(rmse(2:end)); row.FinalRMSE=rmse(end); row.PartitionMax=part; row.MinEta=lo; row.MaxEta=hi;
  row=aggregateRow(row,D,seed,refs{end},p); row.RefR2Slope=refSlope; row.R2SlopeErrorPct=100*abs(row.R2Slope-refSlope)/abs(refSlope);
  a=A(A.Seed==seed & A.Model==tag,:); assert(height(a)==1);
  metrics={'FinalRMSE','MeanPositiveTimeRMSE','FinalInterfaceRMSE','IC_RMSE','PDE_Uniform_RMSE','PDE_Interface_RMSE','BC_RMSE','FinalAreaRelativeErrorPct','R2SlopeErrorPct','MeanTJAngleMAE','MeanTJPositionError','PartitionMax','ValidTJCount','ExpectedTJCount','PrematureAreaLoss'};
  tol=[1e-6 1e-6 1e-6 1e-6 2e-5 2e-5 2e-5 1e-8 1e-8 .02 1e-5 2e-7 0 0 0];
  pass=true;
  for j=1:numel(metrics)
   k=metrics{j}; delta=abs(double(row.(k))-asNumber(a.(k))); ok=isfinite(delta)&&delta<=tol(j); pass=pass&&ok;
   checks=[checks;table(seed,tag,string(k),asNumber(a.(k)),double(row.(k)),delta,tol(j),ok,'VariableNames',{'Seed','Model','Metric','Stored','Recomputed','AbsDifference','Tolerance','Pass'})];
  end
  pd=sortrows(P(P.Seed==seed & P.Model==tag,:),{'Time','Side'}); D=sortrows(D,{'Time','Side'});
  assert(isequal(pd.Time,D.Time)&&isequal(pd.Side,D.Side));
  physok=all(abs(pd.Area-D.Area)<1e-10)&&all(abs(pd.Energy-D.Energy)<1e-6)&&all(abs(pd.RMSE-D.RMSE)<1e-6)&&all(abs(pd.InterfaceRMSE-D.InterfaceRMSE)<1e-6)&&isequal(logical(asNumber(pd.Valid)),D.Valid)&&all(abs(pd.TJAngleMAE-D.TJAngleMAE)<.02)&&all(abs(pd.TJPositionError-D.TJPositionError)<1e-5);
  row.SnapshotMaxDifference=md; row.MaxRMSEDifference=rd; row.PhysicalCSVPass=physok;
  row.AuditPass=pass&&physok&&md<1e-5&&rd<1e-6&&part<1e-6&&lo>=0&&hi<=1+1e-6;
  results=[results;row]; D.Seed=repmat(seed,height(D),1); physical=[physical;D];
  fprintf('Snapshot max difference %.3g; RMSE difference %.3g; audit pass %d\n',md,rd,row.AuditPass);
  writetable(results,fullfile(out,'E01_3_Verified_IndividualSeeds.csv')); writetable(checks,fullfile(out,'E01_3_MetricChecks.csv')); writetable(physical,fullfile(out,'E01_3_Physical.csv')); writetable(inventory,fullfile(out,'E01_3_CheckpointInventory.csv'));
 end
end
% Junction-specific refinement at native resolution, fixed physical diagnostic radius.
H=load(fullfile(old,'E01_Refinement.mat')); assert(isequal(H.times,times));
fields={H.coarse,refs,H.fine,H.doubleDt,H.half}; names=["N101","N201","N401","dt2e-4","dt5e-5"];
J=table(); JJ=nan(5,numel(times),2,6);
for g=1:5
 for j=1:numel(times)
  E=fields{g}{j}; N=size(E,1); xx=linspace(-1,1,N);
  for s=1:2
   side=2*s-3; [cx,cy,q]=junction(E,xx,xx,side,0,side*p.b,.25); ang=sectors(E,xx,xx,cx,cy,.06); valid=q<.015&&all(isfinite(ang));
   JJ(g,j,s,:)=reshape([cx cy ang double(valid)],1,1,1,6);
   J=[J;table(names(g),N,times(j),side,cx,cy,q,ang(1),ang(2),ang(3),valid,'VariableNames',{'Grid','N','Time','Side','TJx','TJy','EqualPhaseResidual','Angle1','Angle2','Angle3','Valid'})];
  end
 end
end
K=table(); pairs=[1 2;2 3;4 2;2 5]; labels=["SpatialCoarse","SpatialFine","TemporalCoarse","TemporalFine"];
for g=1:4
 for j=1:numel(times)
  for s=1:2
   u=reshape(JJ(pairs(g,1),j,s,:),1,6); v=reshape(JJ(pairs(g,2),j,s,:),1,6); ok=u(6)==1&&v(6)==1;
   pe=NaN; ae=NaN; if ok, pe=norm(u(1:2)-v(1:2)); ae=mean(abs(u(3:5)-v(3:5))); end
   K=[K;table(labels(g),times(j),2*s-3,pe,ae,ok,'VariableNames',{'Comparison','Time','Side','PositionDifference','AngleMAE','Valid'})];
  end
 end
end
writetable(J,fullfile(out,'E01_4_FDM_TJ_Native.csv')); writetable(K,fullfile(out,'E01_4_FDM_TJ_Refinement.csv'));
G=groupsummary(results,'Model',{'mean','std'},{'FinalRMSE','FinalInterfaceRMSE','FinalAreaRelativeErrorPct','R2SlopeErrorPct','MeanTJAngleMAE','MeanTJPositionError','ValidTJCount'});
writetable(G,fullfile(out,'E01_3_Verified_MeanStd.csv')); disp(G);
for g=1:4
 Z=K(K.Comparison==labels(g)&K.Time>0,:); fprintf('%s: valid %d/%d; max position difference %.8g; max angle MAE %.8g deg\n',labels(g),nnz(Z.Valid),height(Z),max(Z.PositionDifference),max(Z.AngleMAE));
end
fprintf('Networks PASS: %d/9; checkpoint inventory: %d/360; reference TJ valid: %d/%d\n',nnz(results.AuditPass),sum(inventory.CheckpointCount),nnz(J.Valid),height(J));
fprintf('Audit outputs: %s\n',out);
assert(all(results.AuditPass)&&all(J.Valid),'Audit flagged discrepancies; inspect saved CSVs.');
fprintf('E01_3 AUDIT PASS (reference geometry differences reported separately)\n');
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


function u=initialField(z,p)
x=double(z(1,:)); y=double(z(2,:));
a=0.5*(1+tanh(ellipseLevel(x,y,p)/p.delta)); q=0.5*(1-tanh(x/p.delta));
u=single([a;q.*(1-a);(1-q).*(1-a)]);
end

function d=toDL(z), d=dlarray(gpuArray(single(z)),'CB'); end

function a=scalar(x), a=double(gather(extractdata(x))); end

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

function v=asNumber(x)
if islogical(x)||isnumeric(x), v=double(x); else, z=lower(string(x)); v=str2double(z); v(z=="true")=1; v(z=="false")=0; end
end
