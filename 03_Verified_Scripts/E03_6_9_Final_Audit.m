function E03_6_9_Final_Audit
% Read-only saved-network audit and postprocessing. No training or FDM integration.
work=fileparts(fileparts(mfilename('fullpath')));
base=fullfile(work,'04_Additional_Experiments','E03_Anisotropic_GB');
old=fullfile(base,'E03_4_5_20261211_190424_940'); new=fullfile(base,'E03_5b_20261211_213449_228');
source=fullfile(base,'E03_3_20261211_154718_478');
R=load(fullfile(source,'NAC_Anisotropic_Reference.mat')); S=load(fullfile(old,'seed_2026','Configuration.mat'));
p=R.p; x=R.x; y=R.y; times=R.times; refs=R.refs;
assert(isequaln(S.p,p)&&isequal(S.times,times)&&p.epsilon==.04&&p.rho==.001);
assert(canUseGPU,'GPU required for residual audit');
out=fullfile(work,'05_Results','E03_Final',['run_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(out)); mkdir(out); diary(fullfile(out,'E03_6_9_Report.txt')); cleaner=onCleanup(@()diary('off'));
Reg=table(); Ang=table(); Response=table(); [X,Y]=meshgrid(x,y);
% Reference-specific masks and original diagnostic centers.
J=zeros(numel(times),2,3);
for k=1:numel(times), for s=1:2
 side=2*s-3; [cx,cy,q]=junction(refs{k},x,y,side,0,side*p.b,.25); J(k,s,:)=reshape([cx cy q],1,1,3); assert(q<.015);
end, end
A=readtable(fullfile(new,'E03_5_All9_IndividualSeeds.csv'),'TextType','string');
P=readtable(fullfile(new,'E03_5_All9_Physical.csv'),'TextType','string');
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
  writetable(results,fullfile(out,'E03_6_Verified_IndividualSeeds.csv')); writetable(checks,fullfile(out,'E03_6_MetricChecks.csv')); writetable(physical,fullfile(out,'E03_6_Physical.csv')); writetable(inventory,fullfile(out,'E03_6_CheckpointInventory.csv'));

  % Regional SSE and diagnostic sensitivity, using independently regenerated fields.
  for k=1:numel(times)
   Pk=sn{k}; Fk=double(refs{k}); sq=(Pk-Fk).^2; Qk=sort(Fk,3,'descend'); im=Qk(:,:,2)>=.1; tm=false(size(X));
   for s=1:2, tm=tm|hypot(X-J(k,s,1),Y-J(k,s,2))<=.06; end
   masks={~im&~tm,im&~tm,tm}; names=["Bulk","Interface_nonTJ","TJ_disk"]; ss=0;
   assert(all(sum(cat(3,masks{:}),3)==1,'all'));
   for m=1:3
    n=nnz(masks{m}); v=sum(sq(repmat(masks{m},1,1,3))); ss=ss+v;
    Reg=[Reg;table(seed,tag,times(k),names(m),n,sqrt(v/(3*n)),v,v/max(sum(sq,'all'),eps),'VariableNames',{'Seed','Model','Time','Region','GridPoints','RMSE','SSE','SSEFraction'})];
   end
   assert(abs(ss-sum(sq,'all'))<1e-9*max(1,ss));
   for s=1:2
    side=2*s-3; [cx,cy,q]=junction(Pk,x,y,side,0,side*p.b,.25);
    for rad=[.04 .06 .08 .10]
     pa=sectors(Pk,x,y,cx,cy,rad); ra=sectors(Fk,x,y,J(k,s,1),J(k,s,2),rad);
     ok=q<.015&&J(k,s,3)<.015&&all(isfinite(pa))&&all(isfinite(ra)); ae=NaN; if ok, ae=mean(abs(pa-ra)); end
     Ang=[Ang;table(seed,tag,times(k),side,rad,ae,ok,'VariableNames',{'Seed','Model','Time','Side','Radius','AngleMAE','Valid'})];
    end
   end
  end
  writetable(Reg,fullfile(out,'E03_8_RegionalErrors.csv')); writetable(Ang,fullfile(out,'E03_8_RadiusDetails.csv'));
 end
end

assert(all(results.AuditPass),'Audit discrepancies: inspect output CSVs');
assert(height(Reg)==162&&height(Ang)==432&&sum(inventory.CheckpointCount)==360);
metrics=["FinalRMSE","FinalInterfaceRMSE","FinalAreaRelativeErrorPct","R2SlopeErrorPct","MeanTJAngleMAE","MeanTJPositionError"];
G=groupsummary(results,'Model',{'mean','std'},cellstr(metrics)); writetable(G,fullfile(out,'E03_6_Verified_MeanStd.csv')); disp(G);
A0=readtable(fullfile(work,'06_Figures','E01_5_6_Comparison','run_20261207_103842_849','E01_Comparison_Individual.csv'),'TextType','string');
for j=1:height(results), for m=metrics
 A0=[A0;table("Anisotropic",string(results.Model(j)),results.Seed(j),m,results.(m)(j),'VariableNames',{'Geometry','Model','Seed','Metric','Value'})];
end, end
assert(height(A0)==162); writetable(A0,fullfile(out,'E03_7_ThreeBenchmarks.csv'));
GS=groupsummary(A0,{'Geometry','Model','Metric'},{'mean','std'},'Value'); writetable(GS,fullfile(out,'E03_7_ThreeBenchmarkSummary.csv'));
B=readtable(fullfile(new,'Isotropic_PINN_on_Anisotropic_Reference_All9.csv'),'TextType','string'); assert(height(B)==9);

I=readtable(fullfile(work,'05_Results','B10_1_Final_Inventory','20261205_151456_064','Model_Inventory.csv'),'TextType','string');
for j=1:height(B)
 ix=I.Model==B.Model(j)&I.Horizon==5&I.Seed==B.Seed(j); assert(nnz(ix)==1); Q=load(I.FinalPath(ix),'cpuNet','times'); assert(isequal(Q.times(:),times(:)));
 [rr,~,~,~,ss]=gridMetrics(dlupdate(@gather,Q.cpuNet),x,y,times,refs,p.T);
 dd=physicalDiagnostics(B.Model(j),ss,refs,x,y,times,p); row=aggregateRow(table(B.Model(j),rr(end),'VariableNames',{'Model','FinalRMSE'}),dd,B.Seed(j),refs{end},p); row.R2SlopeErrorPct=100*abs(row.R2Slope-refSlope)/abs(refSlope);
 for m=metrics, assert(abs(row.(m)-B.(m)(j))<1e-6,'Cross-physics baseline mismatch'); end
end

Effects=table(); Cross=table();
for geom=["Circular","Elliptical","Anisotropic"], for m=metrics
 for pair=1:2
  tags=["NAC_U","NAC_I","NAC_ITJ"]; a=sortrows(A0(A0.Geometry==geom&A0.Metric==m&A0.Model==tags(pair),:),'Seed'); b=sortrows(A0(A0.Geometry==geom&A0.Metric==m&A0.Model==tags(pair+1),:),'Seed'); assert(isequal(a.Seed,b.Seed)&&height(a)==3);
  d=100*(a.Value-b.Value)./a.Value; Effects=[Effects;table(geom,m,tags(pair),tags(pair+1),mean(d),std(d),100*(mean(a.Value)-mean(b.Value))/mean(a.Value),nnz(b.Value<a.Value),'VariableNames',{'Geometry','Metric','Baseline','Comparison','MeanPairedReductionPct','SDPairedReductionPct','ReductionOfMeansPct','ImprovedSeeds'})];
 end
end, end
for j=1:height(results), for m=metrics
 q=B(B.Seed==results.Seed(j)&B.Model==results.Model(j),:); assert(height(q)==1); a=q.(m); b=results.(m)(j);
 Cross=[Cross;table(results.Seed(j),string(results.Model(j)),m,a,b,100*(a-b)/a,'VariableNames',{'Seed','Model','Metric','IsotropicTrained','AnisotropicTrained','ReductionPct'})];
end, end
writetable(Effects,fullfile(out,'E03_7_PairedEffects.csv')); writetable(Cross,fullfile(out,'E03_7_CrossPhysics.csv')); writetable(groupsummary(Cross,{'Model','Metric'},{'mean','std'},'ReductionPct'),fullfile(out,'E03_7_CrossPhysicsSummary.csv'));
RG=groupsummary(Reg,{'Model','Time','Region'},{'mean','std'},{'RMSE','SSEFraction'}); writetable(RG,fullfile(out,'E03_8_RegionalSummary.csv'));
Ang.Valid=double(Ang.Valid); AR=groupsummary(Ang(Ang.Time>0,:),{'Seed','Model','Radius'},{'mean','sum'},{'AngleMAE','Valid'}); assert(all(AR.GroupCount==10)); AR.mean_AngleMAE(AR.sum_Valid<10)=NaN;
for j=1:height(results), q=AR(AR.Seed==results.Seed(j)&AR.Model==results.Model(j)&abs(AR.Radius-.06)<1e-9,:); assert(height(q)==1&&q.sum_Valid==10&&abs(q.mean_AngleMAE-results.MeanTJAngleMAE(j))<.02); end
AG=groupsummary(AR,{'Model','Radius'},{'mean','std','min'},{'mean_AngleMAE','sum_Valid'}); writetable(AR,fullfile(out,'E03_8_RadiusBySeed.csv')); writetable(AG,fullfile(out,'E03_8_RadiusSummary.csv'));
% Incorrect shrinkage retained, not filtered. Positive-time sector errors by seed.
writetable(results(:,{'Seed','Model','R2Slope','RefR2Slope','R2SlopeErrorPct','MeanTJPositionError'}),fullfile(out,'E03_8_Kinetics.csv'));
colors=[0 .35 .65;.82 .30 .08;.20 .55 .28]; tags=["NAC_U","NAC_I","NAC_ITJ"]; labels=["U","I","ITJ"]; geoms=["Circular","Elliptical","Anisotropic"];
f=figure('Color','w','Position',[100 100 1350 800]); tiledlayout(2,3,'TileSpacing','compact');
for m=metrics, nexttile; hold on;
 for g=1:3, for j=1:3
 q=A0(A0.Geometry==geoms(g)&A0.Model==tags(j)&A0.Metric==m,:); pos=(g-1)*4+j; scatter(pos+[-.12 0 .12],q.Value,28,colors(j,:),'filled'); errorbar(pos,mean(q.Value),std(q.Value),'d','Color',colors(j,:),'MarkerFaceColor','w','LineWidth',1.3);
 end,end
 xticks([1:3 5:7 9:11]); xticklabels(repmat(labels,1,3)); title(strrep(m,'_',' ')); grid on;
end
sgtitle('Circular isotropic | Elliptical isotropic | Circular anisotropic (left to right)'); savefigs(f,out,'E03_F5_ThreeBenchmarks');
f=figure('Color','w','Position',[100 100 1100 800]); tiledlayout(2,2); cols=["Area","Angle1","TJPositionError","TJAngleMAE"];
for m=cols, nexttile; hold on;
 for j=1:3
 q=physical(physical.Model==tags(j)&physical.Side==1,:); g=groupsummary(q,'Time',{'mean','std'},char(m)); errorbar(g.Time,g.('mean_'+m),g.('std_'+m),'-o','Color',colors(j,:),'LineWidth',1.4,'DisplayName',labels(j));
 end
 if m=="Area", plot(times,R.F.Area,'k--','DisplayName','FDM'); elseif m=="Angle1", q=physical(physical.Model==tags(1)&physical.Seed==2026&physical.Side==1,:); plot(q.Time,q.RefAngle1,'k--','DisplayName','FDM'); end
 xlabel('Time'); ylabel(m); grid on; legend('Location','best');
end
savefigs(f,out,'E03_F6_PhysicalEvolution_UpperTJ');
f=figure('Color','w','Position',[100 100 1100 450]); tiledlayout(1,2); nexttile; hold on;
for j=1:3, q=RG(RG.Model==tags(j)&RG.Time==5,:); [ok,ix]=ismember(["Bulk","Interface_nonTJ","TJ_disk"],q.Region); assert(all(ok)); errorbar((1:3)+(j-2)*.12,q.mean_RMSE(ix),q.std_RMSE(ix),'o','Color',colors(j,:),'DisplayName',labels(j)); end
xticks(1:3); xticklabels({'Bulk','Interface','TJ disk'}); ylabel('Final regional RMSE'); legend; grid on; nexttile; hold on;
for j=1:3, q=sortrows(AG(AG.Model==tags(j),:),'Radius'); v=q.mean_mean_AngleMAE; v(q.min_sum_Valid<10)=NaN; errorbar(q.Radius,v,q.std_mean_AngleMAE,'-o','Color',colors(j,:),'DisplayName',labels(j)); end
xlabel('Diagnostic radius'); ylabel('TJ angle MAE (deg)'); legend; grid on; savefigs(f,out,'E03_F7_Regional_Radius');
f=figure('Color','w','Position',[100 100 1000 450]); tiledlayout(1,2); nexttile; hold on; plot(times,R.F.Area,'k--','DisplayName','FDM');
for seed=2026:2028, q=physical(physical.Model=="NAC_ITJ"&physical.Seed==seed&physical.Side==1,:); plot(q.Time,q.Area,'-o','DisplayName',string(seed)); end
xlabel('Time'); ylabel('Central grain area'); legend; grid on; nexttile; hold on;
for seed=2026:2028, q=physical(physical.Model=="NAC_ITJ"&physical.Seed==seed&physical.Side==1,:); plot(q.Time,q.Energy-q.Energy(1),'-o','DisplayName',string(seed)); end
plot(times,R.F.Energy-R.F.Energy(1),'k--','DisplayName','FDM'); xlabel('Time'); ylabel('Energy change'); legend; grid on; savefigs(f,out,'E03_F8_KineticFailure');
fprintf('E03 AUDIT PASS: %d/9 networks, %d/360 checkpoints; output %s\n',nnz(results.AuditPass),sum(inventory.CheckpointCount),out);
end
function savefigs(f,out,n)
set(findall(f,'Type','axes'),'FontName','Times New Roman','FontSize',12);
exportgraphics(f,fullfile(out,[n '.png']),'Resolution',600); exportgraphics(f,fullfile(out,[n '.pdf']),'ContentType','vector'); savefig(f,fullfile(out,[n '.fig'])); close(f);
end
function v=asNumber(x)
if islogical(x)||isnumeric(x), v=double(x); else, z=lower(string(x)); v=str2double(z); v(z=="true")=1; v(z=="false")=0; end
end

function row=aggregateRow(row,M,seed,ref,p)
row.Seed=seed; pos=M(M.Time>0,:); fin=M(M.Time==max(M.Time),:); valid=pos.Valid;
row.FinalInterfaceRMSE=fin.InterfaceRMSE(1);
% Anisotropic circular reference dominant-phase area at final time.
[~,lab]=max(ref,[],3); ar=nnz(lab==1)*p.dx*p.dy;
assert(ar>0); row.FinalAreaRelativeErrorPct=100*fin.AreaError(1)/ar;
row.MeanTJAngleMAE=mean(pos.TJAngleMAE(valid)); row.MeanTJPositionError=mean(pos.TJPositionError(valid));
row.ValidTJCount=nnz(valid); row.ExpectedTJCount=height(pos);
[~,ia]=unique(M.Time); fit=polyfit(M.Time(ia),M.Area(ia)/pi,1);
row.R2Slope=fit(1); row.PrematureAreaLoss=any(M.Area==0);
end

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
    [jx,jy]=flux(ex,ey,p.epsilon,p.kappa,p.rho);
    exx=dlgradient(sum(jx,'all'),X,'EnableHigherDerivatives',true,'RetainData',true);
    eyy=dlgradient(sum(jy,'all'),Y,'EnableHigherDerivatives',true,'RetainData',true);
    if i==1, lap=exx+eyy; etime=et; else, lap=[lap;exx+eyy]; etime=[etime;et]; end
end
Q=p.A*eta-p.B*eta.^3-2*eta.*(sum(eta.^2,1)-eta.^2);
G=(p.L/p.alpha_t)*(Q+lap);
if normed, G=G-eta.*sum(G,1); end
R=etime/p.T-G;
end
function D=boundaryResidual(net,z,nx,ny,p)
X=z(1,:); Y=z(2,:); T=z(3,:); eta=forward(net,[X;Y;T]);
for i=1:3
    [ex,ey]=dlgradient(sum(eta(i,:),'all'),X,Y,'EnableHigherDerivatives',true,'RetainData',true);
    [jx,jy]=flux(ex,ey,p.epsilon,p.kappa,p.rho); d=(jx.*nx+jy.*ny)/p.kappa;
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
D=dlfeval(@boundaryResidual,net,toDL(VB),toDL(nx),toDL(ny),p); bc=sqrt(scalar(mean(D.^2,'all')));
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
  M=[M;table(tag,times(k),side,sqrt(mean(D.^2,'all')),sqrt(mean(D(mask).^2)),area,abs(area-ar),energy(P,p),energy(E,p),max(abs(sum(P,3)-1),[],'all'),xc,yc,xr,yr,pa(1),pa(2),pa(3),ra(1),ra(2),ra(3),ae,pe,valid,'VariableNames',{'Model','Time','Side','RMSE','InterfaceRMSE','Area','AreaError','Energy','RefEnergy','PartitionMax','TJx','TJy','RefTJx','RefTJy','Angle1','Angle2','Angle3','RefAngle1','RefAngle2','RefAngle3','TJAngleMAE','TJPositionError','Valid'})];
 end
end
end
function v=energy(E,p)
b=-p.A/2*sum(E.^2,3)+p.B/4*sum(E.^4,3); for i=1:3, for j=i+1:3, b=b+E(:,:,i).^2.*E(:,:,j).^2; end, end
[~,Eg]=gradOp(E,p.dx,volumes(size(E,1),p.dx),p.epsilon,p.kappa,p.rho); v=Eg+sum(volumes(size(E,1),p.dx).*b,'all');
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
% Algebraically equivalent normalized form; avoids powers of tiny denominators.
d=s+rho^2; root=sqrt(d); u=x./root; v=y./root;
H=u.^4-6*u.^2.*v.^2+v.^4; a=1+e*H;
ax=e*(4*u.^3-12*u.*v.^2-4*H.*u)./root;
ay=e*(4*v.^3-12*v.*u.^2-4*H.*v)./root;
jx=k*(a.^2.*x+s.*a.*ax); jy=k*(a.^2.*y+s.*a.*ay); F=k/2*s.*a.^2;
end

