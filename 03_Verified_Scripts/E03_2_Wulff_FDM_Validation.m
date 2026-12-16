function E03_2_Wulff_FDM_Validation
% Separate two-grain, area-constrained relaxation; NOT the unmodified NAC dynamics.
% Binary NAC on eta=[u,1-u,0] reduces to L*(div J-W'(u)).
% Constrain integral h(u), h=u^2*(3-2u), using a global Lagrange multiplier.
root=fileparts(fileparts(mfilename('fullpath')));
base=fullfile(root,'04_Additional_Experiments','E03_Anisotropic_GB');
assert(isfolder(base),'Run E03.1 first.');
source=fullfile(base,'E03_1_20261211_143644_911','E03_1_Theory.mat');
assert(isfile(source),'Missing verified theory MAT file.');
p=load(source); assert(p.fluxError<1e-8 && p.isoError<1e-14 && p.lmin>0);
out=fullfile(base,['E03_2_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]); mkdir(out);
diary(fullfile(out,'E03_2_Report.txt')); cleaner=onCleanup(@()diary('off')); %#ok<NASGU>
% Pilot horizon 20; extend if shape has not stabilized. Avoid near-threshold .06 until .04 passes.
% Columns: epsilon, grid nodes, dt, rho. Fine time and regularization tests at .04.
cases=[0 201 .004 1e-3; .02 201 .004 1e-3; .04 201 .004 1e-3; .04 401 .001 1e-3; .04 201 .002 1e-3; .04 201 .004 1e-4];
names=["Iso201","Ani02_201","Ani04_201","Ani04_401","Ani04_TimeFine","Ani04_RhoFine"];
T=20; times=[0 1 2 5 10 15 20]; allHist=table(); summary=table(); results=cell(size(cases,1),1);
for k=1:size(cases,1)
 e=cases(k,1); N=cases(k,2); dt=cases(k,3); rho=cases(k,4);
 fprintf('\n=== %s: epsilon %.3f N %d dt %.4g rho %.4g ===\n',names(k),e,N,dt,rho);
 [R,H]=simulate(e,N,dt,rho,p,T,times,names(k)); results{k}=R; allHist=[allHist;H]; %#ok<AGROW>
 save(fullfile(out,char(names(k)+".mat")),'R','H','-v7.3');
 summary=[summary;H(end,:)]; %#ok<AGROW>
 writetable(allHist,fullfile(out,'E03_2_History.csv')); writetable(summary,fullfile(out,'E03_2_Summary.csv'));
end
% Compare normalized radial profiles at final time; relative RMS / R0.
ref=results{3}; comp=table();
for j=4:6
 r=results{j}; dr=(r.radial(:,end)-ref.radial(:,end))/p.R0;
 comp=[comp;table(names(j),sqrt(mean(dr.^2)),max(abs(dr)),abs(r.mass(end)-r.mass(1))/r.mass(1),'VariableNames',{'ComparisonToAni04_201','RadialRelativeRMSE','RadialRelativeMax','RelativeMassDrift'})]; %#ok<AGROW>
end
writetable(comp,fullfile(out,'E03_2_Refinement.csv'));
f=figure('Color','w','Position',[80 80 1150 850]); tl=tiledlayout(f,2,3,'Padding','compact','TileSpacing','compact');
for j=1:3
 r=results{j}; ax=nexttile(tl); hold(ax,'on');
 contour(ax,r.x,r.x,r.U(:,:,end),[.5 .5],'b','LineWidth',1.5);
 % Scale theoretical Wulff contour to the measured .5-contour area.
 w=r.theoryXY*sqrt(r.contourArea(end)/(pi*p.R0^2)); plot(ax,w(:,1),w(:,2),'r--','LineWidth',1.5);
 axis(ax,'equal'); xlim(ax,[-.4 .4]); ylim(ax,[-.4 .4]); title(ax,sprintf('epsilon = %.2f',cases(j,1))); xlabel(ax,'x'); ylabel(ax,'y'); grid(ax,'on');
 legend(ax,{'FDM u=0.5','Equal-area Wulff'},'Location','southoutside');
end
ax=nexttile(tl); hold(ax,'on'); for j=1:4, plot(ax,times,results{j}.shapeRMSE,'-o','DisplayName',char(names(j))); end; xlabel(ax,'Time'); ylabel(ax,'Radial RMSE / R_0'); grid(ax,'on'); legend(ax,'Location','best');
ax=nexttile(tl); hold(ax,'on'); for j=1:4, plot(ax,times,results{j}.energy-results{j}.energy(1),'-o','DisplayName',char(names(j))); end; xlabel(ax,'Time'); ylabel(ax,'Energy change'); grid(ax,'on');
ax=nexttile(tl); hold(ax,'on'); for j=1:4, plot(ax,times,(results{j}.mass/results{j}.mass(1)-1),'-o','DisplayName',char(names(j))); end; xlabel(ax,'Time'); ylabel(ax,'Relative diffuse area change'); grid(ax,'on');
set(findall(f,'Type','axes'),'FontName','Times New Roman','FontSize',11); exportgraphics(f,fullfile(out,'E03_2_Wulff_FDM.png'),'Resolution',300); exportgraphics(f,fullfile(out,'E03_2_Wulff_FDM.pdf'),'ContentType','vector'); savefig(f,fullfile(out,'E03_2_Wulff_FDM.fig'));
disp(summary); disp(comp); fprintf('\nE03.2 PILOT COMPLETE (assess equilibrium and refinement before PINN): %s\n',out);
end
function [R,H]=simulate(e,N,dt,rho,p,T,times,name)
x=linspace(-1,1,N); dx=x(2)-x(1); [X,Y]=meshgrid(x,x); u=.5*(1+tanh((p.R0-hypot(X,Y))/.04));
% Trapezoidal nodal volumes; variational gradient stencil with four corner gradients per cell.
w=ones(N,1); w([1 end])=.5; vol=w*w'*dx^2;
M0=sum(vol.*smoothArea(u),'all'); target=M0; steps=round(times/dt); assert(max(abs(steps*dt-times))<1e-9);
th=linspace(0,2*pi,1441)'; th(end)=[]; a=1+e*cos(4*th); ap=-4*e*sin(4*th); s=p.R0/sqrt(1-7.5*e^2); theoryXY=s*[a.*cos(th)-ap.*sin(th),a.*sin(th)+ap.*cos(th)];
R=struct('x',x,'times',times,'U',zeros(N,N,numel(times)),'radial',zeros(numel(th),numel(times)),'theoryXY',theoryXY,'mass',zeros(size(times)),'energy',zeros(size(times)),'contourArea',zeros(size(times)),'shapeRMSE',zeros(size(times)));
H=table(); j=1; timer=tic; globalMin=min(u,[],'all'); globalMax=max(u,[],'all'); maxMassDrift=0;
for n=0:round(T/dt)
 if n==steps(j)
  [D,Egrad]=gradOp(u,dx,vol,e,p.kappa,rho); %#ok<ASGLU>
  E=Egrad+sum(vol.*(.5*u.^2.*(1-u).^2),'all'); M=sum(vol.*smoothArea(u),'all');
  [rad,area,err]=shape(u,x,th,theoryXY,p.R0);
  R.U(:,:,j)=u; R.radial(:,j)=rad*sqrt(pi*p.R0^2/area); R.mass(j)=M; R.energy(j)=E; R.contourArea(j)=area; R.shapeRMSE(j)=err;
  change=NaN; if j>1, change=sqrt(mean((R.radial(:,j)-R.radial(:,j-1)).^2))/p.R0; end
  H=[H;table(name,e,N,dt,rho,times(j),M,abs(M-M0)/M0,area,E,err,change,globalMin,globalMax,maxMassDrift,toc(timer),'VariableNames',{'Case','Epsilon','N','dt','Rho','Time','DiffuseArea','RelativeMassDrift','ContourArea','Energy','RadialRelativeRMSE','ChangeFromPreviousSnapshot','MinU','MaxU','MaxMassDrift','ElapsedSeconds'})]; %#ok<AGROW>
  fprintf('t=%g shape RMSE/R0=%.6g area drift=%.3g energy=%.10g change=%.4g bounds=[%.5g %.5g]\n',times(j),err,abs(M-M0)/M0,E,change,globalMin,globalMax);
  if j==numel(times), break; end; j=j+1;
 end
 D=gradOp(u,dx,vol,e,p.kappa,rho); rate=D+u.*(1-u).*(2*u-1); hp=6*u.*(1-u);
 lambda=sum(vol.*hp.*rate,'all')/sum(vol.*hp.^2,'all'); v=u+dt*p.L*(rate-lambda*hp);
 % Small correction along old h' enforces discrete diffuse area exactly to roundoff.
 for it=1:4
  residual=sum(vol.*smoothArea(v),'all')-target;
  if abs(residual)<1e-13, break; end
  deriv=sum(vol.*(6*v.*(1-v)).*hp,'all'); assert(isfinite(deriv)&&abs(deriv)>1e-12,'Area correction failed');
  v=v-(residual/deriv)*hp;
 end
 u=v; if any(~isfinite(u),'all'), error('Nonfinite field at step %d',n); end
 globalMin=min(globalMin,min(u,[],'all')); globalMax=max(globalMax,max(u,[],'all'));
 assert(globalMin>=-1e-5 && globalMax<=1+1e-5,'Phase bounds exceeded; reduce dt or review model.');
 maxMassDrift=max(maxMassDrift,abs(sum(vol.*smoothArea(u),'all')-target)/target); assert(maxMassDrift<1e-8,'Area correction drift');
end
end
function h=smoothArea(u), h=u.^2.*(3-2*u); end
function [D,E]=gradOp(u,dx,vol,e,k,rho)
% Cell energy is mean of the four corner-gradient energies. Its exact negative
% discrete gradient divided by nodal control volume produces D (natural zero flux).
gx=diff(u,1,2)/dx; gy=diff(u,1,1)/dx;
a=gx(1:end-1,:); b=gx(2:end,:); c=gy(:,1:end-1); d=gy(:,2:end);
[ax,cy,Eac]=flux(a,c,e,k,rho); [bx,dy,Ebd]=flux(b,d,e,k,rho);
[ax2,dy2,Ead]=flux(a,d,e,k,rho); [bx2,cy2,Ebc]=flux(b,c,e,k,rho);
fx=zeros(size(gx)); fy=zeros(size(gy));
fx(1:end-1,:)=fx(1:end-1,:)+(ax+ax2)/4; fx(2:end,:)=fx(2:end,:)+(bx+bx2)/4;
fy(:,1:end-1)=fy(:,1:end-1)+(cy+cy2)/4; fy(:,2:end)=fy(:,2:end)+(dy+dy2)/4;
D=zeros(size(u)); D(:,1:end-1)=D(:,1:end-1)+dx*fx; D(:,2:end)=D(:,2:end)-dx*fx;
D(1:end-1,:)=D(1:end-1,:)+dx*fy; D(2:end,:)=D(2:end,:)-dx*fy; D=D./vol;
if nargout>1, E=dx^2/4*sum(Eac+Ebd+Ead+Ebc,'all'); end
end
function [jx,jy,F]=flux(x,y,e,k,rho)
s=x.^2+y.^2; if e==0, jx=k*x; jy=k*y; F=k/2*s; return; end
d=s+rho^2; H=x.^4-6*x.^2.*y.^2+y.^4; a=1+e*H./d.^2;
ax=e*((4*x.^3-12*x.*y.^2)./d.^2-4*H.*x./d.^3); ay=e*((4*y.^3-12*y.*x.^2)./d.^2-4*H.*y./d.^3);
jx=k*(a.^2.*x+s.*a.*ax); jy=k*(a.^2.*y+s.*a.*ay); F=k/2*s.*a.^2;
end
function [rad,area,err]=shape(u,x,th,W,R0)
r=linspace(0,.7,701); V=interp2(x,x,u,cos(th)*r,sin(th)*r,'linear'); rad=zeros(size(th));
for q=1:numel(th)
 ids=find(V(q,1:end-1)>=.5 & V(q,2:end)<.5); assert(isscalar(ids),'Contour not single-valued along a ray'); k=ids; rad(q)=r(k)+(r(k+1)-r(k))*(V(q,k)-.5)/(V(q,k)-V(q,k+1));
end
area=polyarea(rad.*cos(th),rad.*sin(th));
% Wulff parameter is normal angle; interpolate by polar angle for radial comparison.
phi=mod(atan2(W(:,2),W(:,1)),2*pi); [phi,idx]=sort(phi); rw=hypot(W(idx,1),W(idx,2)); [phi,ia]=unique(phi); rw=rw(ia);
rw=interp1([phi(end)-2*pi;phi;phi(1)+2*pi],[rw(end);rw;rw(1)],th,'linear');
err=sqrt(mean((rad*sqrt(pi*R0^2/area)-rw).^2))/R0;
end
