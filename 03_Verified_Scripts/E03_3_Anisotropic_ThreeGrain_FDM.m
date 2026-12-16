function E03_3_Anisotropic_ThreeGrain_FDM
% Three-grain NAC, no global area constraint, no clipping/renormalization.
% MATLAB R2025a. Uses exact variational stencil of E03.2, vectorized in phase.
root=fileparts(fileparts(mfilename('fullpath'))); a=fullfile(root,'04_Additional_Experiments');
base=fullfile(a,'E03_Anisotropic_GB');
thpath=fullfile(base,'E03_1_20261211_143644_911','E03_1_Theory.mat');
wpath=fullfile(base,'E03_2_20261211_144933_037','E03_2_Summary.csv');
oldpath=fullfile(a,'B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat');
assert(isfile(thpath)&&isfile(wpath)&&isfile(oldpath),'Required verified sources missing');
th=load(thpath); assert(th.fluxError<1e-8 && th.isoError<1e-14 && th.lmin>0);
W=readtable(wpath,'TextType','string'); assert(height(W)==6 && all(W.MaxMassDrift<1e-8) && all(W.RadialRelativeRMSE<.002));
S=load(oldpath,'p','x','y','result','times'); p=S.p; p.T=5; p.rho=1e-3;
assert(p.A==1 && p.B==1 && p.L==5 && p.kappa==.0004 && p.delta==.04 && p.radius0==.3 && p.alpha_t==1);
times=(0:5)'; old=cell(6,1); for j=1:6, ix=find(abs(S.times-times(j))<1e-9); assert(isscalar(ix)); old{j}=double(S.result.snapshots{ix}); end
assert(numel(S.x)==201&&numel(S.y)==201); clear S;
out=fullfile(base,['E03_3_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]); mkdir(out);
diary(fullfile(out,'E03_3_Report.txt')); cleanup=onCleanup(@()diary('off')); %#ok<NASGU>
% Use GPU double if available; CPU remains valid. Override here if desired.
useGPU=canUseGPU; fprintf('GPU enabled: %d (double precision)\n',useGPU);
% Same dt for spatial refinement, separate half-dt at baseline resolution.
C=[0 201 1e-4;.02 201 1e-4;.04 201 1e-4;.04 101 1e-4;.04 401 1e-4;.04 201 5e-5];
names=["Iso201","Ani02_201","Ani04_201","Ani04_101","Ani04_401","Ani04_TimeFine"];
% Check exact isotropic operator identity on interiors and quantify boundary change.
rng(4303); Z=rand(21,21,3); h=.1; v=volumes(21,h); D=gradOp(Z,h,v,0,p.kappa,p.rho);
Dold=p.kappa*((Z([2:end end],:,:)+Z([1 1:end-1],:,:)-2*Z)/h^2+(Z(:,[2:end end],:)+Z(:,[1 1:end-1],:)-2*Z)/h^2);
interior=max(abs(D(2:end-1,2:end-1,:)-Dold(2:end-1,2:end-1,:)),[],'all');
fprintf('Isotropic operator interior max difference %.12g; whole grid %.12g\n',interior,max(abs(D-Dold),[],'all')); assert(interior<1e-12);

% Discrete directional derivative test for the SAME energy and flux stencil.
P=randn(size(Z)); P=P/norm(P(:)); step=1e-5;
[D,E0]=gradOp(Z,h,v,.04,p.kappa,p.rho); %#ok<ASGLU>
[~,Ep]=gradOp(Z+step*P,h,v,.04,p.kappa,p.rho); [~,Em]=gradOp(Z-step*P,h,v,.04,p.kappa,p.rho);
fd=(Ep-Em)/(2*step); analytic=-sum(v.*D.*P,'all');
err=abs(fd-analytic); fprintf('Discrete energy directional derivative difference %.12g\n',err); assert(err<1e-8);
[x0,y0]=meshgrid(linspace(-1,1,201)); u0=.5*(1+tanh((p.radius0-hypot(x0,y0))/p.delta)); q0=.5*(1-tanh(x0/p.delta));
Einit=cat(3,u0,q0.*(1-u0),(1-q0).*(1-u0)); assert(max(abs(Einit-old{1}),[],'all')<1e-12,'Initial field differs from original');

R=cell(6,1); M=table(); J=table();
for k=1:6
 fprintf('\n=== %s: epsilon %.3f N %d dt %.4g ===\n',names(k),C(k,1),C(k,2),C(k,3));
 [r,m,j]=simulate(p,C(k,1),C(k,2),C(k,3),times,names(k),useGPU); R{k}=r; M=[M;m]; J=[J;j]; %#ok<AGROW>
 save(fullfile(out,char(names(k)+".mat")),'r','m','j','-v7.3');
 writetable(M,fullfile(out,'E03_3_Physical.csv')); writetable(J,fullfile(out,'E03_3_Junctions.csv'));
end
% Store a dedicated PINN-compatible reference, with unchanged naming conventions.
r=R{3}; refs=r.refs; x=r.x; y=x; F=M(M.Case==names(3),:); p.dx=x(2)-x(1); p.dy=p.dx; p.dt=C(3,3); p.epsilon=.04; p.b=p.radius0;
save(fullfile(out,'NAC_Anisotropic_Reference.mat'),'refs','x','y','times','F','p','-v7.3');
% Compare physical signal and numerical differences on common coincident grids.
% For spatial orders both pairs are evaluated on the SAME 101 grid.
pairs=[1 2;1 3;4 3;3 5;3 6]; labels=["Anisotropy02","Anisotropy04","SpatialCoarse","SpatialFine","TemporalFine"];
T=table(); TJ=table();
for k=1:6
 A=R{1}.refs{k}; B=old{k}; d=A-B;
 T=[T;table("LegacyStencilComparison",times(k),sqrt(mean(d.^2,'all')),max(abs(d),[],'all'),'VariableNames',{'Comparison','Time','FieldRMSE','MaxAbs'})]; %#ok<AGROW>
 if k==1, assert(max(abs(d),[],'all')<1e-12,'Initial field differs from original'); end
end
for q=1:size(pairs,1)
 ia=pairs(q,1); ib=pairs(q,2); a1=R{ia}; b1=R{ib};
 Ncommon=min(numel(a1.x),numel(b1.x)); if q==3||q==4, Ncommon=101; end
 sa=(numel(a1.x)-1)/(Ncommon-1); sb=(numel(b1.x)-1)/(Ncommon-1); assert(sa==round(sa)&&sb==round(sb));
 for k=1:6
  A=a1.refs{k}(1:sa:end,1:sa:end,:); B=b1.refs{k}(1:sb:end,1:sb:end,:); d=A-B;
  T=[T;table(labels(q),times(k),sqrt(mean(d.^2,'all')),max(abs(d),[],'all'),'VariableNames',{'Comparison','Time','FieldRMSE','MaxAbs'})]; %#ok<AGROW>
  for side=[-1 1]
   ja=J(J.Case==names(ia)&J.Time==times(k)&J.Side==side,:); jb=J(J.Case==names(ib)&J.Time==times(k)&J.Side==side,:);
   valid=ja.Valid&&jb.Valid; pe=NaN; ae=NaN;
   if valid, pe=hypot(ja.TJx-jb.TJx,ja.TJy-jb.TJy); ae=mean(abs(ja{1,{'Angle1','Angle2','Angle3'}}-jb{1,{'Angle1','Angle2','Angle3'}})); end
   TJ=[TJ;table(labels(q),times(k),side,pe,ae,valid,'VariableNames',{'Comparison','Time','Side','TJPositionDifference','TJAngleMAE','Valid'})]; %#ok<AGROW>
  end
 end
end
writetable(T,fullfile(out,'E03_3_FieldComparisons.csv')); writetable(TJ,fullfile(out,'E03_3_TJComparisons.csv'));
co=T.FieldRMSE(T.Comparison=="SpatialCoarse"); fi=T.FieldRMSE(T.Comparison=="SpatialFine"); te=T.FieldRMSE(T.Comparison=="TemporalFine"); sig=T.FieldRMSE(T.Comparison=="Anisotropy04");
O=table(times,co,fi,log2(co./fi),te,sig,sig./fi,'VariableNames',{'Time','SpatialCoarse','SpatialFine','ObservedSpatialOrder','TemporalFine','AnisotropySignal','SignalToFineDifference'}); writetable(O,fullfile(out,'E03_3_Convergence.csv'));
% Disclose the screening thresholds, not formal error bounds. Final signal and
% refinement are compared descriptively; no ranking of future PINN outcomes.
validAll=all(J.Valid); refined=all(fi(2:end)<co(2:end)); gate=validAll&&refined&&max(fi(2:end))<.002&&max(te(2:end))<1e-5&&sig(end)>3*fi(end);
K=table(); for k=1:6
 rows=M.Case==names(k); yk=M.R2(rows); coeff=polyfit(M.Time(rows),yk,1); ee=M.Energy(rows);
 K=[K;table(names(k),coeff(1),ee(end)-ee(1),sum(diff(ee)>1e-10),'VariableNames',{'Case','R2Slope','EnergyChange','SampledEnergyIncreases'})]; %#ok<AGROW>
end
writetable(K,fullfile(out,'E03_3_Kinetics.csv')); disp(K);
disp(O); disp(M(M.Time==5,:)); disp(TJ(TJ.Time==5,:)); fprintf('Screening gate: %d (valid=%d spatial decrease=%d)\n',gate,validAll,refined);
% Figure compares same-stencil isotropic/anisotropic evolution, and reference diagnostics.
f=figure('Color','w','Visible','off','Position',[80 80 1200 950]); tl=tiledlayout(f,4,3,'TileSpacing','compact','Padding','compact');
colors=[.92 .68 .30;.53 .72 .80;.65 .79 .64];
for k=1:3
 for j=[1 4 6]
  ax=nexttile(tl); [~,lab]=max(R{k}.refs{j},[],3); imagesc(ax,R{k}.x,R{k}.x,lab); set(ax,'YDir','normal'); colormap(ax,colors); clim(ax,[1 3]); axis(ax,'image'); xlim(ax,[-.5 .5]); ylim(ax,[-.5 .5]); title(ax,sprintf('epsilon=%.2f, t=%g',C(k,1),times(j))); xlabel(ax,'x'); ylabel(ax,'y');
 end
end
ax=nexttile(tl); hold(ax,'on'); for k=1:3, rows=M.Case==names(k); plot(ax,M.Time(rows),M.Area(rows),'-o','DisplayName',sprintf('epsilon=%.2f',C(k,1))); end; xlabel(ax,'Time'); ylabel(ax,'Central grain area'); legend(ax,'Location','best'); grid(ax,'on');
ax=nexttile(tl); hold(ax,'on'); for k=1:3, rows=M.Case==names(k); E=M.Energy(rows); plot(ax,M.Time(rows),E-E(1),'-o'); end; xlabel(ax,'Time'); ylabel(ax,'Energy change'); grid(ax,'on');
ax=nexttile(tl); hold(ax,'on'); for k=1:3, rows=J.Case==names(k)&J.Side==1; plot(ax,J.Time(rows),J.Angle1(rows),'-o'); end; xlabel(ax,'Time'); ylabel(ax,'Upper TJ grain-1 sector (deg)'); grid(ax,'on');
set(findall(f,'Type','axes'),'FontName','Times New Roman','FontSize',11); exportgraphics(f,fullfile(out,'E03_3_Evolution.png'),'Resolution',300); exportgraphics(f,fullfile(out,'E03_3_Evolution.pdf'),'ContentType','vector'); savefig(f,fullfile(out,'E03_3_Evolution.fig'));
fprintf('E03.3 COMPLETE: %s\n',out); fprintf('Do not train until reference and TJ refinement results are reviewed.\n');
end
function [r,M,J]=simulate(p,e,N,dt,times,name,useGPU)
x=linspace(-1,1,N); h=x(2)-x(1); [X,Y]=meshgrid(x,x); u=.5*(1+tanh((p.radius0-hypot(X,Y))/p.delta)); q=.5*(1-tanh(X/p.delta)); E=cat(3,u,q.*(1-u),(1-q).*(1-u)); v=volumes(N,h);
if useGPU, E=gpuArray(E); v=gpuArray(v); end
steps=round(times/dt); assert(max(abs(steps*dt-times))<1e-9); r=struct('x',x,'refs',{cell(6,1)},'times',times,'epsilon',e,'dt',dt,'rho',p.rho); M=table(); J=table(); j=1; timer=tic;
% Track bounds and sum at snapshots and every 100 steps; no repair.
lo=inf; hi=-inf; part=0;
for n=0:steps(end)
 if mod(n,100)==0||n==steps(j)
  lo=min(lo,double(gather(min(E,[],'all')))); hi=max(hi,double(gather(max(E,[],'all')))); part=max(part,double(gather(max(abs(sum(E,3)-1),[],'all'))));
  assert(isfinite(lo)&&isfinite(hi)&&isfinite(part)&&lo>=-1e-8&&hi<=1+1e-8&&part<1e-8,'Phase bounds or partition failure at step %d',n);
 end
 if n==steps(j)
  U=gather(E); r.refs{j}=U; [~,Eg]=gradOp(U,h,volumes(N,h),e,p.kappa,p.rho);
  bulk=-p.A/2*sum(U.^2,3)+p.B/4*sum(U.^4,3)+U(:,:,1).^2.*U(:,:,2).^2+U(:,:,1).^2.*U(:,:,3).^2+U(:,:,2).^2.*U(:,:,3).^2;
  energy=Eg+sum(volumes(N,h).*bulk,'all'); [~,lab]=max(U,[],3); area=nnz(lab==1)*h^2;
  M=[M;table(name,e,N,dt,times(j),area,area/pi,energy,part,lo,hi,toc(timer),'VariableNames',{'Case','Epsilon','N','dt','Time','Area','R2','Energy','PartitionMax','MinEta','MaxEta','ElapsedSeconds'})]; %#ok<AGROW>
  for side=[-1 1]
   [cx,cy,mis]=junction(U,x,x,side,0,side*p.radius0,.25); ang=sectors(U,x,x,cx,cy,.06); valid=mis<.015&&all(isfinite(ang));
   J=[J;table(name,times(j),side,cx,cy,mis,ang(1),ang(2),ang(3),valid,'VariableNames',{'Case','Time','Side','TJx','TJy','Mismatch','Angle1','Angle2','Angle3','Valid'})]; %#ok<AGROW>
  end
  fprintf('t=%g area=%.6f E=%+.10f partition=%.3e bounds=[%.5g %.5g] elapsed=%.1fs\n',times(j),area,energy,part,lo,hi,toc(timer));
  if j==numel(times), break; end; j=j+1;
 end
 Q=p.A*E-p.B*E.^3-2*E.*(sum(E.^2,3)-E.^2);
 D=gradOp(E,h,v,e,p.kappa,p.rho); G=p.L*(Q+D); E=E+dt*(G-E.*sum(G,3));
end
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
d=s+rho^2; H=x.^4-6*x.^2.*y.^2+y.^4; a=1+e*H./d.^2;
ax=e*((4*x.^3-12*x.*y.^2)./d.^2-4*H.*x./d.^3); ay=e*((4*y.^3-12*y.*x.^2)./d.^2-4*H.*y./d.^3);
jx=k*(a.^2.*x+s.*a.*ax); jy=k*(a.^2.*y+s.*a.*ay); F=k/2*s.*a.^2;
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
