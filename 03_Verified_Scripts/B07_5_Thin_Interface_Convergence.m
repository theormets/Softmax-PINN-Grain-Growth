%% B07.5: NAC thin-interface grid/time refinement. No PINN training.
clear; clc;
work=fileparts(fileparts(mfilename('fullpath')));
baseDir=fullfile(work,'04_Additional_Experiments','B07_3_Thin_Interface_FDM','20261204_080152_690');
baseFile=fullfile(baseDir,'NAC_Extended.mat');
assert(isfile(baseFile),'Missing B07.3 reference: %s',baseFile);
out=fullfile(work,'04_Additional_Experiments','B07_5_Thin_Interface_Convergence',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
mkdir(out); diary(fullfile(out,'B07_5_Report.txt')); diary on;
times=[0;1;2;5;10;15;20];
S=load(baseFile,'p','x','y','times','result'); p=S.p;
assert(p.A==1 && p.B==1 && p.L==5 && p.alpha_t==1 && p.kappa==0.0004 && p.delta==0.04 && p.dt==1e-4,'Unexpected reference parameters');
assert(numel(S.x)==201 && numel(S.y)==201 && S.result.normalized);
assert(max(abs(S.x-linspace(-1,1,201)))<1e-10 && max(abs(S.y-linspace(-1,1,201)))<1e-10);
base=cell(numel(times),1);
for j=1:numel(times)
 [d,k]=min(abs(S.times-times(j))); assert(d<1e-9); base{j}=S.result.snapshots{k};
end
clear S;
fprintf('B07.5 | %s | %s\n',version,out); disp(p);
configs=[101 1e-4;401 1e-4;201 2e-4;201 5e-5];
runs=cell(4,1); checks=table();
for k=1:4
 n=configs(k,1); dt=configs(k,2); timer=tic;
 fprintf('\n=== N=%d dt=%.8g ===\n',n,dt);
 [sn,x,diag]=solveNAC(n,dt,times,p);
 elapsed=toc(timer);
 runs{k}=sn;
 row=table(n,dt,diag(1),diag(2),diag(3),elapsed,'VariableNames',{'N','dt','MaxPartitionError','MinEta','MaxEta','Seconds'});
 checks=[checks;row]; disp(row);
 save(fullfile(out,sprintf('N%d_dt%.8g.mat',n,dt)),'sn','x','times','p','dt','diag','-v7.3');
 writetable(checks,fullfile(out,'B07_5_RunChecks.csv'));
end
% Nested grids. For spatial order, both differences use the same 101-grid nodes.
restrict=@(C,r)cellfun(@(E)E(1:r:end,1:r:end,:),C,'UniformOutput',false);
b101=restrict(base,2); f201=restrict(runs{2},2); f101=restrict(runs{2},4);
pairs={runs{1},b101; b101,f101; base,f201; runs{3},base; base,runs{4}};
names=["space_101_vs_201_common101";"space_201_vs_401_common101";"space_201_vs_401_common201";"time_2e-4_vs_1e-4";"time_1e-4_vs_5e-5"];
rows=table(); err=zeros(numel(times),5);
for k=1:5
 for j=1:numel(times)
  d=pairs{k,1}{j}-pairs{k,2}{j}; err(j,k)=sqrt(mean(d.^2,'all'));
  rows=[rows;table(names(k),times(j),err(j,k),max(abs(d),[],'all'),'VariableNames',{'Comparison','Time','RMSE','MaxDiff'})];
 end
end
orderS=nan(size(times)); orderT=orderS;
ix=err(:,1)>0 & err(:,2)>0 & times>0; orderS(ix)=log2(err(ix,1)./err(ix,2));
ix=err(:,4)>0 & err(:,5)>0 & times>0; orderT(ix)=log2(err(ix,4)./err(ix,5));
orders=table(times,orderS,orderT,'VariableNames',{'Time','SpatialOrderCommon101','TemporalOrder'});
% Compare physical metrics on each native mesh; discrete area may have tie/grid sensitivity.
allRuns={runs{1},base,runs{2},runs{3},runs{4}}; cfg=[101 1e-4;201 1e-4;401 1e-4;201 2e-4;201 5e-5]; phys=table();
for k=1:5
 n=cfg(k,1); dt=cfg(k,2); h=2/(n-1);
 for j=1:numel(times)
  E=allRuns{k}{j}; [~,lab]=max(E,[],3); a=nnz(lab==1)*h^2; a05=nnz(E(:,:,1)>0.5)*h^2;
  width=nnz(E(end,:,2)>0.1 & E(end,:,2)<0.9)*h;
  phys=[phys;table(n,dt,times(j),a,sqrt(a/pi),a05,max(E(:,:,1),[],'all'),width,'VariableNames',{'N','dt','Time','DominantArea','Radius','ThresholdArea','PeakEta1','PlanarWidth10_90'})];
 end
end
writetable(rows,fullfile(out,'B07_5_Convergence.csv')); writetable(orders,fullfile(out,'B07_5_ObservedOrders.csv')); writetable(phys,fullfile(out,'B07_5_PhysicalMetrics.csv'));
fprintf('\n=== CONVERGENCE AT T=5,10,20 ===\n'); disp(rows(ismember(rows.Time,[5 10 20]),:)); disp(orders);
fprintf('\n=== PHYSICAL METRICS AT T=20 ===\n'); disp(phys(phys.Time==20,:));
fprintf('\nB07.5 COMPLETE: %s\n',out); diary off;
function [sn,x,diag]=solveNAC(n,dt,times,p)
x=linspace(-1,1,n); h=x(2)-x(1); [X,Y]=meshgrid(x,x);
assert(dt*(p.L/p.alpha_t)*p.kappa*2/h^2<=0.5,'Diffusion CFL exceeded');
a=0.5*(1+tanh((p.radius0-hypot(X,Y))/p.delta)); q=0.5*(1-tanh(X/p.delta));
E=cat(3,a,q.*(1-a),(1-q).*(1-a));
steps=round(times/dt); assert(max(abs(steps*dt-times))<1e-9);
sn=cell(numel(times),1); sn{1}=E; j=2;
diag=[max(abs(sum(E,3)-1),[],'all'),min(E(:)),max(E(:))];
for s=1:steps(end)
 Q=p.A*E-p.B*E.^3-2*E.*(sum(E.^2,3)-E.^2);
 lap=(E([2:end end],:,:)+E([1 1:end-1],:,:)-2*E)/h^2+(E(:,[2:end end],:)+E(:,[1 1:end-1],:)-2*E)/h^2;
 G=(p.L/p.alpha_t)*(Q+p.kappa*lap); G=G-E.*sum(G,3); E=E+dt*G;
 assert(all(isfinite(E(:))),'Nonfinite FDM solution');
 diag=[max(diag(1),max(abs(sum(E,3)-1),[],'all')),min(diag(2),min(E(:))),max(diag(3),max(E(:)))];
 if j<=numel(times) && s==steps(j)
  sn{j}=E; fprintf('t=%g | partition=%.3e | bounds=[%.8g,%.8g]\n',times(j),diag(1),diag(2),diag(3)); j=j+1;
 end
end
end
