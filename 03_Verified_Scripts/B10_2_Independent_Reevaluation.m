function B10_2_Independent_Reevaluation
% Read-only CPU inference and automatic differentiation. No optimization.
work=fileparts(fileparts(mfilename('fullpath')));
inv=fullfile(work,'05_Results','B10_1_Final_Inventory','20261205_151456_064','Model_Inventory.csv');
M=portable_readtable(inv,'TextType','string'); assert(height(M)==19 && all(M.InventoryPass));
out=fullfile(work,'05_Results','B10_2_Independent_Reevaluation',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(out)); mkdir(out);
diary(fullfile(out,'B10_2_Report.txt')); cleanup=onCleanup(@() diary('off'));
S=load(fullfile(work,'04_Additional_Experiments','B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat'),'p','x','y','result','times');
A=table(); G=table(); P=table(); C=table();
% Tolerances are audit thresholds, not physical accuracy targets.
tolField=1e-5; tolMetric=1e-6; tolDerivativeAbs=1e-5; tolDerivativeRel=1e-3;
for i=1:height(M)
 tag=M.Model(i); T=M.Horizon(i); seed=M.Seed(i); path=M.FinalPath(i);
 fprintf('\n[%d/19] %s T=%d seed=%d\n',i,tag,T,seed); timer=tic;
 try
 B=load(path,'cpuNet','p','cfg','x','y','times','snaps','rmse','row');
 V=load(fullfile(fileparts(path),'Configuration.mat'),'V','VI','VB','VIC');
 p=B.p; assert(p.T==T && isequal(B.x,S.x) && isequal(B.y,S.y));
 for f={'A','B','L','alpha_t','kappa','delta','radius0','dx','dy'}, name=f{1}; assert(abs(p.(name)-S.p.(name))<1e-12); end
 times=B.times(:); assert(isequal(times,(0:T)')); refs=cell(size(times));
 for j=1:numel(times), [d,k]=min(abs(S.times(:)-times(j))); assert(d<1e-8); refs{j}=S.result.snapshots{k}; end
 net=dlupdate(@gather,B.cpuNet);
 [r,part,lo,hi,sn]=gridMetrics(net,B.x,B.y,times,refs,T);
 maxDiff=0; Q=table();
 for j=1:numel(times)
   E=double(refs{j}); E0=double(refs{1}); pred=double(sn{j}); old=double(B.snaps{j}); delta=pred-old;
   md=max(abs(delta),[],'all'); maxDiff=max(maxDiff,md); stationary=sqrt(mean((E-E0).^2,'all')); skill=NaN; if stationary>0, skill=1-r(j)/stationary; end
   q=sort(E,3,'descend'); mask=repmat(q(:,:,2)>=.1,1,1,3); err=pred-E;
   Q=[Q;table(tag,T,seed,times(j),r(j),B.rmse(j),abs(r(j)-B.rmse(j)),md,sqrt(mean(delta.^2,'all')),sqrt(mean(err(mask).^2)),stationary,skill,'VariableNames',{'Model','Horizon','Seed','Time','RMSE','StoredRMSE','RMSEDifference','SnapshotMaxDifference','SnapshotRMSEDifference','InterfaceRMSE','StationaryRMSE','Skill'})];
 end
 [ru,ri,bc]=validate(net,V.V,V.VI,V.VB,p,true);
 ic=sqrt(mean((predictCPU(net,V.VIC)-double(initialField(V.VIC,p))).^2,'all'));
 calc=[ic ru ri bc]; stored=[B.row.IC_RMSE B.row.PDE_Uniform_RMSE B.row.PDE_Interface_RMSE B.row.BC_RMSE];
 derivativeOK=all(abs(calc-stored)<=tolDerivativeAbs+tolDerivativeRel*abs(stored));
 metricDiff=max(abs(r(:)-B.rmse(:))); partitionDiff=abs(part-B.row.PartitionMax);
 hard=~startsWith(tag,"NAC_Soft"); pass=maxDiff<=tolField && metricDiff<=tolMetric && partitionDiff<=tolField && derivativeOK && all(isfinite(r)) && lo>=-1e-7 && hi<=1+1e-7 && (~hard || part<1e-6);
 D=physicalDiagnostics(tag,sn,refs,B.x,B.y,times,p); D.Horizon=repmat(T,height(D),1); D.Seed=repmat(seed,height(D),1);
 K=constraintDiagnostics(tag,sn,times,net,V.V,V.VI); K.Horizon=repmat(T,height(K),1); K.Seed=repmat(seed,height(K),1);
 pos=D.Time>0; valid=pos&D.Valid; fin=D.Time==T;
 row=table(tag,T,seed,r(end),mean(r(2:end)),Q.InterfaceRMSE(end),ic,ru,ri,bc,stored(1),stored(2),stored(3),stored(4),part,partitionDiff,maxDiff,metricDiff,derivativeOK,mean(D.TJAngleMAE(valid),'omitnan'),mean(D.TJPositionError(valid),'omitnan'),sum(valid),sum(pos),mean(D.AreaError(fin)),B.row.Seconds,toc(timer),pass,"",'VariableNames',{'Model','Horizon','Seed','FinalRMSE','MeanPositiveTimeRMSE','FinalInterfaceRMSE','IC_RMSE','PDE_Uniform_RMSE','PDE_Interface_RMSE','BC_RMSE','StoredIC','StoredPDE_U','StoredPDE_I','StoredBC','PartitionMax','PartitionDifference','SnapshotMaxDifference','MaxRMSEDifference','DerivativePass','MeanTJAngleMAE','MeanTJPositionError','ValidTJCount','ExpectedTJCount','FinalAreaAbsError','TrainingSeconds','AuditSeconds','AuditPass','Note'});
 G=[G;Q]; P=[P;D]; C=[C;K]; A=[A;row];
 fprintf('PASS=%d | snapshot max diff %.3e | RMSE diff %.3e | final RMSE %.8g | PDE check %d | TJ %d/%d\n',pass,maxDiff,metricDiff,r(end),derivativeOK,sum(valid),sum(pos));
 catch ME
 fprintf(2,'AUDIT ERROR: %s\n',getReport(ME,'extended','hyperlinks','off'));
 writetable(table(tag,T,seed,string(ME.message),'VariableNames',{'Model','Horizon','Seed','Error'}),fullfile(out,sprintf('Error_%02d.csv',i)));
 end
 if ~isempty(A), writetable(A,fullfile(out,'Model_Reevaluation.csv')); end
 if ~isempty(G), writetable(G,fullfile(out,'All_TimeMetrics.csv')); end
 if ~isempty(P), writetable(P,fullfile(out,'All_Physical.csv')); end
 if ~isempty(C), writetable(C,fullfile(out,'All_PartitionMetrics.csv')); end
end
fprintf('\nB10.2 evaluated %d/19; passing %d/19\nOutput: %s\n',height(A),sum(A.AuditPass),out); disp(A(:,{'Model','Horizon','Seed','FinalRMSE','SnapshotMaxDifference','MaxRMSEDifference','DerivativePass','ValidTJCount','AuditPass'}));
end

function u=initialField(z,p)
x=double(z(1,:)); y=double(z(2,:));
a=0.5*(1+tanh((p.radius0-sqrt(x.^2+y.^2+1e-12))/p.delta)); q=0.5*(1-tanh(x/p.delta));
u=single([a;q.*(1-a);(1-q).*(1-a)]);
end
function d=toDL(z), d=dlarray(single(z),'CB'); end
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

function C=constraintDiagnostics(tag,snaps,times,net,V,VI)
C=table();
for j=1:numel(times)
 d=sum(double(snaps{j}),3)-1;
 C=[C;table(tag,"Grid",times(j),sqrt(mean(d.^2,'all')),max(abs(d),[],'all'),'VariableNames',{'Model','Region','Time','SumRMSE','SumMax'})];
end
for region=["UniformValidation","InterfaceValidation"]
 Z=V; if region=="InterfaceValidation", Z=VI; end
 d=sum(predictCPU(net,Z),1)-1;
 C=[C;table(tag,region,NaN,sqrt(mean(d.^2,'all')),max(abs(d),[],'all'),'VariableNames',{'Model','Region','Time','SumRMSE','SumMax'})];
end
end
