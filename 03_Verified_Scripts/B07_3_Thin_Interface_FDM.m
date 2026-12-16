%% B07.3: Thin-interface NAC feasibility; no training.
clear; clc;
work=fileparts(fileparts(mfilename('fullpath')));
ref=fullfile(work,'04_Additional_Experiments','B01_FDM_Reference');
out=fullfile(work,'04_Additional_Experiments','B07_3_Thin_Interface_FDM',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(out); diary(fullfile(out,'B07_3_Report.txt')); diary on;
labels="NAC"; times=(0:0.1:20)'; summary=table();
fig=figure('Visible','off','Color','w','Position',[50 50 1500 500]); tiledlayout(2,7,'TileSpacing','compact','Padding','compact');
for c=1:1
 S=load(fullfile(ref,char(labels(c)+"_Smooth_IC.mat"))); p=S.p; x=S.x; y=S.y;
 p.L=5; p.alpha_t=1; p.kappa=0.0004; p.delta=0.04;
 [X,Y]=meshgrid(x,y); r=hypot(X,Y);
 e1=0.5*(1+tanh((p.radius0-r)/p.delta)); q=0.5*(1-tanh(X/p.delta));
 E0=cat(3,e1,q.*(1-e1),(1-q).*(1-e1)); E=E0; normalized=true; disp(p);
 [~,lab0]=max(E0,[],3); steps=round(times/p.dt); assert(max(abs(steps*p.dt-times))<1e-9);
 assert(p.dt*(p.L/p.alpha_t)*p.kappa*(1/p.dx^2+1/p.dy^2)<=0.5);
 snaps=cell(numel(times),1); M=zeros(numel(times),13); k=1; prev=energy(E,p); rises=0; maxRise=0; maxSum=0; lo=inf; hi=-inf; timer=tic;
 for s=0:steps(end)
  if s>0
   Q=p.A*E-p.B*E.^3-2*E.*(sum(E.^2,3)-E.^2);
   lap=(E([2:end end],:,:)+E([1 1:end-1],:,:)-2*E)/p.dy^2+(E(:,[2:end end],:)+E(:,[1 1:end-1],:)-2*E)/p.dx^2;
   G=(p.L/p.alpha_t)*(Q+p.kappa*lap); if normalized, G=G-E.*sum(G,3); end
   E=E+p.dt*G;
  end
  assert(all(isfinite(E(:))),'Nonfinite solution'); en=energy(E,p); rise=en-prev; if s>0 && rise>1e-10, rises=rises+1; end; maxRise=max(maxRise,rise); prev=en;
  se=max(abs(sum(E,3)-1),[],'all'); mn=min(E(:)); mx=max(E(:)); maxSum=max(maxSum,se); lo=min(lo,mn); hi=max(hi,mx);
  if k<=numel(times) && s==steps(k)
   snaps{k}=E; [~,lab]=max(E,[],3); area=nnz(lab==1)*p.dx*p.dy; a05=nnz(E(:,:,1)>0.5)*p.dx*p.dy;
   M(k,:)=[times(k),en,se,mn,mx,area,sqrt(area/pi),a05,mean(lab~=lab0,'all'),sqrt(mean((E-E0).^2,'all')),max(E(:,:,1),[],'all'),sum(E(:,:,1),'all')*p.dx*p.dy,nnz(E(end,:,2)>0.1 & E(end,:,2)<0.9)*p.dx];
   if abs(times(k)-round(times(k)))<1e-9, fprintf('%s t=%g area=%.6f R=%.6f E=%+.8f partition=%.3e\n',labels(c),times(k),area,sqrt(area/pi),en,se); end
   k=k+1;
  end
 end
 T=array2table(M,'VariableNames',{'Time','Energy','PartitionMax','MinEta','MaxEta','Grain1Area','Radius','ThresholdArea','ChangedLabelFraction','StationaryRMSE','PeakEta1','IntegratedEta1','PlanarWidth10_90'});
 
 result=struct('label',labels(c),'normalized',normalized,'snapshots',{snaps},'metrics',T);
 save(fullfile(out,char(labels(c)+"_Extended.mat")),'result','p','x','y','times','-v7.3'); writetable(T,fullfile(out,char(labels(c)+"_Metrics.csv")));
 summary=[summary;table(labels(c),rises,maxRise,maxSum,lo,hi,toc(timer),'VariableNames',{'Equation','EnergyRiseSteps','MaxEnergyRise','MaxPartitionError','MinEta','MaxEta','Seconds'})];
 for t=[0 1 2 5 10 15 20]
  j=find(abs(times-t)<1e-9,1); nexttile; imagesc(x,y,max(0,min(1,snaps{j}))); axis image xy off; title(sprintf('%s | t=%g',labels(c),t));
 end
 for t=[0 1 2 5 10 15 20]
  j=find(abs(times-t)<1e-9,1); [~,lab]=max(snaps{j},[],3); nexttile; imagesc(x,y,lab); axis image xy off; clim([1 3]); colormap(gca,[1 0 0;0 1 0;0 0 1]); title(sprintf('Labels | t=%g',t));
 end
 disp(T(ismember(round(times,8),[0 1 2 5 10 15 20]),:)); clear S result snaps;
end
writetable(summary,fullfile(out,'B07_3_Summary.csv')); disp(summary); exportgraphics(fig,fullfile(out,'B07_3_Microstructures.png'),'Resolution',200); close(fig);
fprintf('B07.3 COMPLETE: %s\n',out); diary off;
function F=energy(E,p)
bulk=-p.A/2*sum(E.^2,3)+p.B/4*sum(E.^4,3);
for i=1:size(E,3), for j=i+1:size(E,3), bulk=bulk+E(:,:,i).^2.*E(:,:,j).^2; end, end
F=p.dx*p.dy*(sum(bulk,'all')+p.kappa/2*(sum((diff(E,1,2)/p.dx).^2,'all')+sum((diff(E,1,1)/p.dy).^2,'all')));
end
