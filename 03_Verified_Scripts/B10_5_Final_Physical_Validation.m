function B10_5_Final_Physical_Validation
% Read-only audit of stored fields. No training or new FDM simulation.
work=fileparts(fileparts(mfilename('fullpath')));
M=portable_readtable(fullfile(work,'05_Results','B10_1_Final_Inventory','20261205_151456_064','Model_Inventory.csv'),'TextType','string');
assert(height(M)==19 && all(M.InventoryPass));
out=fullfile(work,'05_Results','B10_5_Final_Physical_Validation',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
assert(~isfolder(out)); mkdir(out); diary(fullfile(out,'B10_5_Report.txt')); cl=onCleanup(@()diary('off'));
S=load(fullfile(work,'04_Additional_Experiments','B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat'),'p','x','y','result','times');
G=table(); J=table(); A=table(); H=table(); radii=[.04 .06 .08];
for i=0:height(M)
 if i==0
   tag="FDM"; T=20; seed=0; p=S.p; x=S.x; y=S.y; times=(0:T)'; snaps=cell(size(times));
   for k=1:numel(times), [d,j]=min(abs(S.times(:)-times(k))); assert(d<1e-8); snaps{k}=S.result.snapshots{j}; end
 else
   tag=M.Model(i); T=M.Horizon(i); seed=M.Seed(i);
   B=load(M.FinalPath(i),'p','x','y','times','snaps'); p=B.p; x=B.x; y=B.y; times=B.times(:); snaps=B.snaps;
 end
 assert(isequal(x,S.x)&&isequal(y,S.y)&&isequal(times,(0:T)'));
 Q=table(); K=table(); [X,Y]=meshgrid(x,y);
 for k=1:numel(times)
   [d,j]=min(abs(S.times(:)-times(k))); assert(d<1e-8);
   E=double(snaps{k}); R=double(S.result.snapshots{j}); assert(all(isfinite(E),'all'));
   [~,lab]=max(E,[],3); [~,lr]=max(R,[],3); mask=lab==1; area=nnz(mask)*p.dx*p.dy; ar=nnz(lr==1)*p.dx*p.dy;
   cx=NaN; cy=NaN; if any(mask,'all'), cx=mean(X(mask)); cy=mean(Y(mask)); end
   % Reflection y->-y leaves all phases unchanged; x->-x swaps phases 2 and 3.
   sy=sqrt(mean((E-flip(E,1)).^2,'all')); sx=sqrt(mean((E-flip(E(:,:,[1 3 2]),2)).^2,'all'));
   Q=[Q;table(tag,T,seed,times(k),area,ar,area/pi,ar/pi,nnz(E(:,:,1)>=.5)*p.dx*p.dy,sum(E(:,:,1),'all')*p.dx*p.dy,max(E(:,:,1),[],'all'),cx,cy,sx,sy,energy(E,p),energy(R,p),max(abs(sum(E,3)-1),[],'all'),'VariableNames',{'Model','Horizon','Seed','Time','Area','RefArea','R2','RefR2','ThresholdArea','IntegratedEta1','PeakEta1','CentroidX','CentroidY','SymmetryXRMSE','SymmetryYRMSE','Energy','RefEnergy','PartitionMax'})];
   for side=[-1 1]
     [xc,yc,qc]=junction(E,x,y,side,0,side*p.radius0,.25); [xr,yr,qr]=junction(R,x,y,side,0,side*p.radius0,.25);
     for rad=radii
       pa=sectors(E,x,y,xc,yc,rad); ra=sectors(R,x,y,xr,yr,rad);
       valid=qc<.015&&qr<.015&&all(isfinite(pa))&&all(isfinite(ra));
       ae=NaN; pe=NaN; dev=NaN; refdev=NaN;
       if valid, ae=mean(abs(pa-ra)); pe=hypot(xc-xr,yc-yr); dev=mean(abs(pa-120)); refdev=mean(abs(ra-120)); end
       K=[K;table(tag,T,seed,times(k),side,rad,xc,yc,xr,yr,pa(1),pa(2),pa(3),ra(1),ra(2),ra(3),ae,pe,dev,refdev,valid,'VariableNames',{'Model','Horizon','Seed','Time','Side','Radius','TJx','TJy','RefTJx','RefTJy','Angle1','Angle2','Angle3','RefAngle1','RefAngle2','RefAngle3','AngleMAE','PositionError','Deviation120','RefDeviation120','Valid'})];
     end
   end
 end
 fit=polyfit(times,Q.R2,1); refit=polyfit(times,Q.RefR2,1);
 drop=Q.Energy(1)-Q.Energy(end); refdrop=Q.RefEnergy(1)-Q.RefEnergy(end);
 % Ideal sharp-interface lens with two 120-degree corners, conditional comparator.
 ideal=-4*(p.L/p.alpha_t)*p.kappa/3;
 A=[A;table(tag,T,seed,fit(1),refit(1),ideal,100*abs(fit(1)-refit(1))/abs(refit(1)),drop,refdrop,100*drop/refdrop,sum(diff(Q.Energy)>1e-10),Q.SymmetryXRMSE(end),Q.SymmetryYRMSE(end),Q.CentroidX(end),Q.CentroidY(end),any(Q.Area==0&Q.RefArea>0),'VariableNames',{'Model','Horizon','Seed','R2Slope','RefR2Slope','IdealLensSlope','R2SlopeErrorPct','EnergyDrop','RefEnergyDrop','EnergyCapturedPct','EnergyIncreaseCount','FinalSymmetryXRMSE','FinalSymmetryYRMSE','FinalCentroidX','FinalCentroidY','PrematureAreaLoss'})];
 for rad=radii
   sel=K.Time>0 & K.Radius==rad; v=sel&K.Valid;
   H=[H;table(tag,T,seed,rad,sum(v),sum(sel),mean(K.AngleMAE(v),'omitnan'),mean(K.PositionError(v),'omitnan'),mean(K.Deviation120(v),'omitnan'),mean(K.RefDeviation120(v),'omitnan'),'VariableNames',{'Model','Horizon','Seed','Radius','ValidCount','ExpectedCount','MeanAngleMAE','MeanPositionError','MeanDeviation120','MeanRefDeviation120'})];
 end
 G=[G;Q]; J=[J;K];
 fprintf('%s T=%d seed=%d | slope %.8g | energy increases %d | symmetry y %.4g\n',tag,T,seed,fit(1),sum(diff(Q.Energy)>1e-10),Q.SymmetryYRMSE(end));
 writetable(G,fullfile(out,'Physical_TimeSeries.csv')); writetable(J,fullfile(out,'TJ_RadiusSensitivity.csv')); writetable(A,fullfile(out,'Physical_Summary.csv')); writetable(H,fullfile(out,'TJ_RadiusSummary.csv'));
end
fprintf('B10.5 complete | PINN models %d | PINN snapshots %d | PINN radius-side records %d\n',height(A)-1,sum(G.Model~="FDM"),sum(J.Model~="FDM"));
disp(A); disp(H(H.Radius==.06,:)); fprintf('Output: %s\n',out);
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

