%% Read-only physical validation of completed T=5 thin-interface NAC PINNs.
root=fileparts(fileparts(mfilename('fullpath')));
a=fullfile(root,'04_Additional_Experiments');
ref=fullfile(a,'B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat');
runDir=fullfile(a,'B08_Thin_NAC_Full','run_20261204_124325');
R=load(ref); p=R.p; x=R.x; y=R.y; [X,Y]=meshgrid(x,y);
U=load(fullfile(runDir,'NAC_U_Final.mat'),'snaps','times','rmse','p','x','y');
I=load(fullfile(runDir,'NAC_I_Final.mat'),'snaps','times','rmse','p','x','y');
assert(isequal(U.times,I.times) && isequal(U.times(:),(0:5)'));
for S={U,I}
 s=S{1}; assert(isequal(s.x,x)&&isequal(s.y,y));
 for f={'A','B','L','alpha_t','kappa','delta','radius0','dx','dy','dt'}
  key=f{1}; assert(s.p.(key)==p.(key),['Parameter mismatch: ' key]);
 end
end
out=fullfile(root,'05_Results','B08_2b_Physical_Validation',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
diary(fullfile(out,'B08_2b_Report.txt')); diary on;
M=table(); J=table(); names=["FDM","NAC_U","NAC_I"]; E0=double(R.result.snapshots{1});
fig=figure('Visible','off','Color','w','Position',[30 30 1500 780]); tl=tiledlayout(fig,3,6,'TileSpacing','compact','Padding','compact');
fig2=figure('Visible','off','Color','w','Position',[30 30 1500 780]); tl2=tiledlayout(fig2,3,6,'TileSpacing','compact','Padding','compact');
for k=1:6
 t=U.times(k); [d,j]=min(abs(R.times-t)); assert(d<1e-9); E=double(R.result.snapshots{j});
 Pset={E,double(U.snaps{k}),double(I.snaps{k})};
 [~,labref]=max(E,[],3); sorted=sort(E,3,'descend'); mask=repmat(sorted(:,:,2)>=.1,1,1,3);
 base=sqrt(mean((E-E0).^2,'all'));
 for m=1:3
  P=Pset{m}; assert(isequal(size(P),size(E))&&all(isfinite(P),'all')); D=P-E; rm=sqrt(mean(D.^2,'all'));
  if m==2, assert(abs(rm-U.rmse(k))<1e-6); elseif m==3, assert(abs(rm-I.rmse(k))<1e-6); end
  skill=NaN; if base>0, skill=1-rm/base; end
  [~,lab]=max(P,[],3); e=P(:,:,1); area=nnz(lab==1)*p.dx*p.dy; r=sqrt(area/pi); threshold=nnz(e>.5)*p.dx*p.dy;
  en=energy(P,p); if m==1, assert(abs(en-R.result.metrics.Energy(j))<1e-9); end
  width=nnz(P(end,:,2)>.1 & P(end,:,2)<.9)*p.dx;
  M=[M;table(names(m),t,rm,base,skill,sqrt(mean(D(mask).^2)),area,r,r^2,threshold,sum(e,'all')*p.dx*p.dy,max(e,[],'all'),width,en,max(abs(sum(P,3)-1),[],'all'),mean(lab~=labref,'all'),'VariableNames',{'Model','Time','RMSE','StationaryRMSE','Skill','InterfaceRMSE','Area','Radius','RadiusSquared','ThresholdArea','IntegratedEta1','PeakEta1','PlanarWidth10_90','Energy','PartitionMax','LabelMismatch'})];
  ax=nexttile(tl,(m-1)*6+k); imagesc(ax,x,y,max(0,min(1,P))); axis(ax,'image','xy','off'); title(ax,sprintf('%s | t=%g',names(m),t),'Interpreter','none');
  ax=nexttile(tl2,(m-1)*6+k); imagesc(ax,x,y,lab); axis(ax,'image','xy','off'); colormap(ax,[.85 .15 .15;.15 .65 .25;.15 .35 .85]); clim(ax,[1 3]); hold(ax,'on'); contour(ax,X,Y,double(labref==1),[.5 .5],'k:','LineWidth',1); title(ax,sprintf('%s | t=%g',names(m),t),'Interpreter','none');
  % Locate junctions without imposing symmetry or target angles. Search each half near reference junction.
  for side=[-1 1]
   [xr,yr,qr]=junction(E,x,y,side,0,side*p.radius0,.25);
   [xc,yc,qc]=junction(P,x,y,side,xr,yr,.15);
   for rad=[.04 .06 .08]
    ang=nan(1,3); refang=nan(1,3);
    if qr<.015, refang=sectors(E,x,y,xr,yr,rad); end
    if qc<.015, ang=sectors(P,x,y,xc,yc,rad); end
    valid=all(isfinite(ang))&&all(isfinite(refang));
    J=[J;table(names(m),t,side,rad,xc,yc,qc,hypot(xc-xr,yc-yr),ang(1),ang(2),ang(3),refang(1),refang(2),refang(3),mean(abs(ang-120)),mean(abs(ang-refang)),valid,'VariableNames',{'Model','Time','Side','SamplingRadius','TJx','TJy','EqualityResidual','PositionError','Angle1','Angle2','Angle3','RefAngle1','RefAngle2','RefAngle3','MAE120','MAEvsFDM','Valid'})];
   end
   if qc<.015, plot(ax,xc,yc,'wo','MarkerSize',4,'LineWidth',1); end
  end
 end
end
writetable(M,fullfile(out,'Physical_Metrics.csv')); writetable(J,fullfile(out,'Triple_Junction_Angles.csv'));
exportgraphics(fig,fullfile(out,'Continuous_Microstructures.png'),'Resolution',250); close(fig);
exportgraphics(fig2,fullfile(out,'Dominant_Phase_Maps.png'),'Resolution',250); close(fig2);
fig=figure('Visible','off','Color','w','Position',[30 30 1100 800]); tiledlayout(2,3,'TileSpacing','compact');
for f={'Area','RadiusSquared','Energy','RMSE','InterfaceRMSE','PeakEta1'}
 nexttile; hold on; for m=1:3, q=M(M.Model==names(m),:); plot(q.Time,q.(f{1}),'-o','DisplayName',names(m)); end
 grid on; xlabel('Time'); ylabel(f{1}); legend('Location','best','Interpreter','none');
end
exportgraphics(fig,fullfile(out,'Physical_Evolution.png'),'Resolution',250); close(fig);
fig=figure('Visible','off','Color','w','Position',[30 30 1050 450]); tiledlayout(1,2);
for side=[-1 1]
 nexttile; hold on; for m=1:3, q=J(J.Model==names(m)&J.Side==side&abs(J.SamplingRadius-.06)<1e-9,:); plot(q.Time,q.MAE120,'-o','DisplayName',names(m)); end
 xlabel('Time'); ylabel('Mean absolute deviation from 120 deg'); title(sprintf('Junction side %d, radius 0.06',side)); grid on; legend('Interpreter','none');
end
exportgraphics(fig,fullfile(out,'Triple_Junction_Evolution.png'),'Resolution',250); close(fig);
disp(M(M.Time==5,:)); disp(J(abs(J.SamplingRadius-.06)<1e-9,:)); fprintf('B08.2b COMPLETE: %s\n',out); diary off;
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
