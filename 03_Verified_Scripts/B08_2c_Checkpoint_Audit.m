%% B08.2c — read-only checkpoint diagnostics; no optimizer updates.
root=fileparts(fileparts(mfilename('fullpath')));
a=fullfile(root,'04_Additional_Experiments');
runDir=fullfile(a,'B08_Thin_NAC_Full','run_20261204_124325');
C=load(fullfile(runDir,'Configuration.mat')); p=C.p; cfg=C.cfg;
assert(cfg.T==5 && cfg.epochs==4000 && p.L==5 && p.kappa==0.0004);
R=load(fullfile(a,'B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat'));
x=R.x; y=R.y; times=C.times; refs=cell(numel(times),1);
for k=1:numel(times), [d,j]=min(abs(R.times-times(k))); assert(d<1e-9); refs{k}=double(R.result.snapshots{j}); end
clear R;
assert(canUseGPU,'GPU required for residual evaluation');
% Fixed validation score: uniform PDE + weighted IC/BC MSE; no FDM terms.
% Existing validation sets are reused for comparability. Not independent final test sets.
out=fullfile(root,'05_Results','B08_2c_Checkpoint_Audit',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
diary(fullfile(out,'B08_2c_Report.txt')); diary on;
A=table(); B=table(); tags=["NAC_U","NAC_I"];
% Precompute reference angles and masks at all six times.
J=nan(numel(times),2,5); masks=cell(numel(times),1);
for k=1:numel(times)
 E=refs{k}; q=sort(E,3,'descend'); masks{k}=repmat(q(:,:,2)>=.1,1,1,3);
 for s=1:2
  side=2*s-3; [xc,yc,e]=junction(E,x,y,side,0,side*p.radius0,.25);
  ang=sectors(E,x,y,xc,yc,.06); assert(e<.015 && all(isfinite(ang))); J(k,s,:)=[xc,yc,ang];
 end
end
for tag=tags
 files=dir(fullfile(runDir,char(tag+"_epoch_*.mat"))); assert(numel(files)==40,'Expected 40 checkpoints per model');
 for f=1:numel(files)
  S=load(fullfile(files(f).folder,files(f).name),'cpuNet','epoch','cfg','p','normalized');
  assert(S.normalized && S.cfg.T==cfg.T && S.p.L==p.L && S.p.kappa==p.kappa && S.epoch==100*f);
  net=dlupdate(@gpuArray,S.cpuNet);
  [ru,ri,bc]=validate(net,C.V,C.VI,C.VB,p,true);
  ic=sqrt(mean((predictCPU(S.cpuNet,C.VIC)-double(initialField(C.VIC,p))).^2,'all'));
  score=ru^2+cfg.wIC*ic^2+cfg.wBC*bc^2;
  [rm,part,~,~,sn]=gridMetrics(S.cpuNet,x,y,times,refs,p.T);
  ia=nan(numel(times),1); ae=ia; pos=nan(numel(times),2); angerr=pos;
  for k=1:numel(times)
   P=sn{k}; E=refs{k}; D=P-E; ia(k)=sqrt(mean(D(masks{k}).^2));
   [~,lab]=max(P,[],3); [~,lr]=max(E,[],3); ae(k)=abs(nnz(lab==1)-nnz(lr==1))*p.dx*p.dy;
   for s=1:2
    side=2*s-3; j=reshape(J(k,s,:),1,5);
    % Same fixed initial search region for predictions, no reference centering.
    [xc,yc,e]=junction(P,x,y,side,0,side*p.radius0,.25);
    if e<.015
     ang=sectors(P,x,y,xc,yc,.06);
     if all(isfinite(ang)), angerr(k,s)=mean(abs(ang-j(3:5))); pos(k,s)=hypot(xc-j(1),yc-j(2)); end
    end
    B=[B;table(tag,S.epoch,times(k),side,xc,yc,e,angerr(k,s),pos(k,s),'VariableNames',{'Model','Epoch','Time','Side','TJx','TJy','EqualityResidual','AngleMAEvsFDM','PositionError'})];
   end
  end
  v=angerr(2:end,:); w=pos(2:end,:); count=nnz(isfinite(v));
  A=[A;table(tag,S.epoch,score,ic,ru,ri,bc,mean(rm(2:end)),rm(end),mean(ia(2:end)),ia(end),ae(end),mean(v,'all','omitnan'),mean(w,'all','omitnan'),count,part,'VariableNames',{'Model','Epoch','PhysicsScore','IC_RMSE','PDE_U','PDE_I','BC_RMSE','MeanRMSE','FinalRMSE','MeanInterfaceRMSE','FinalInterfaceRMSE','FinalAreaError','TJAngleMAE','TJPositionMAE','ValidPositiveTJCount','PartitionMax'})];
  fprintf('%s epoch %d | score %.6g | final RMSE %.6g | TJ MAE %.4f | valid %d/10\n',tag,S.epoch,score,rm(end),A.TJAngleMAE(end),count);
  writetable(A,fullfile(out,'Checkpoint_Metrics.csv')); writetable(B,fullfile(out,'Checkpoint_Junctions.csv'));
  clear net S sn;
 end
end
K=table();
for tag=tags
 q=A(A.Model==tag,:); [~,id]=min(q.PhysicsScore); K=[K;q(id,:);q(q.Epoch==4000,:)];
end
writetable(K,fullfile(out,'Physics_Selected_and_Final.csv')); disp(K);
fig=figure('Visible','off','Color','w','Position',[50 50 1100 700]); tiledlayout(2,3);
for field={'PhysicsScore','FinalRMSE','FinalInterfaceRMSE','FinalAreaError','TJAngleMAE','TJPositionMAE'}
 nexttile; hold on; for tag=tags, q=A(A.Model==tag,:); plot(q.Epoch,q.(field{1}),'-o','DisplayName',tag); end
 xlabel('Epoch'); ylabel(field{1},'Interpreter','none'); grid on; legend('Interpreter','none');
end
exportgraphics(fig,fullfile(out,'Checkpoint_Evolution.png'),'Resolution',200); close(fig);
fprintf('B08.2c COMPLETE: %s\n',out); diary off;

function u=initialField(z,p)
x=double(z(1,:)); y=double(z(2,:));
a=0.5*(1+tanh((p.radius0-sqrt(x.^2+y.^2+1e-12))/p.delta)); q=0.5*(1-tanh(x/p.delta));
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
