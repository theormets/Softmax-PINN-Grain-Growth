function E02_Master_Supplementary_Analyses
% Read-only postprocessing, MATLAB R2025a. No optimization or FDM integration.
w=fileparts(fileparts(mfilename('fullpath'))); a=fullfile(w,'04_Additional_Experiments'); r=fullfile(w,'05_Results');
out=fullfile(r,'E02_Supplementary',['run_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]); mkdir(out); diary(fullfile(out,'E02_Report.txt')); cleanup=onCleanup(@()diary('off'));
old=fullfile(a,'E01_Elliptical_Benchmark','20261206_130942_125'); new=fullfile(a,'E01_Elliptical_Benchmark','20261206_201449_647');
cpath=fullfile(a,'B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat'); epath=fullfile(old,'NAC_Ellipse_Reference.mat');
I=portable_readtable(fullfile(r,'B10_1_Final_Inventory','20261205_151456_064','Model_Inventory.csv'),'TextType','string');
C=portable_readtable(fullfile(r,'B10_3_Consolidated_Tables','20261205_152307_039','All19_Verified_Metrics.csv'),'TextType','string');
E=portable_readtable(fullfile(r,'E01_Elliptical_Benchmark','E01_3_Audit_20261207_100713_265','E01_3_Verified_IndividualSeeds.csv'),'TextType','string');
S=load(cpath,'p','x','y','result','times'); H=load(epath); tags=["NAC_U","NAC_I","NAC_ITJ"]; radii=[.04 .06 .08 .10];
Reg=table(); Ang=table(); Cost=table(); Metrics=table(); Prov=table(); rng(4501,'twister'); Z=single([2*rand(2,4096)-1;rand(1,4096)]);
% Recorded FDM timings have different horizons; do not calculate speedup.
FDM=table(["Circular";"Elliptical"],[20;5],[790.168409;99.0],["Recorded T20 total, includes per-step diagnostics";"Recorded elapsed at t=5, rounded to 0.1 s"],[string(cpath);string(epath)],'VariableNames',{'Geometry','Horizon','RecordedSeconds','TimingScope','ReferencePath'}); writetable(FDM,fullfile(out,'E02_FDM_Cost.csv'));
for geom=["Circular","Elliptical"]
 if geom=="Circular", R=S; R.refs=S.result.snapshots; center=S.p.radius0; else, R=H; center=H.p.b; end
 [X,Y]=meshgrid(R.x,R.y); xy=single([X(:)';Y(:)']); refs=cell(6,1); J=zeros(6,2,3);
 for k=1:6
  idx=find(abs(R.times-(k-1))<1e-9); assert(isscalar(idx)); refs{k}=double(R.refs{idx});
  for s=1:2, side=2*s-3; [cx,cy,q]=junction(refs{k},R.x,R.y,side,0,side*center,.25); J(k,s,:)=reshape([cx cy q],1,1,3); assert(q<.015); end
 end
 refBytes=sum(cellfun(@numel,refs))*8;
 for seed=2026:2028
  for tag=tags
   if geom=="Circular"
    ix=I.Model==tag&I.Horizon==5&I.Seed==seed; assert(nnz(ix)==1); path=I.FinalPath(ix); M=C(C.Model==tag&C.Horizon==5&C.Seed==seed,:); recorded=M.TrainingSeconds; scope="Original timer includes training and evaluation";
   else
    src=new; if seed==2026, src=old; end
    path=fullfile(src,sprintf('seed_%d',seed),tag+"_Final.mat"); M=E(E.Model==tag&E.Seed==seed,:); recorded=M.Seconds; scope="Physics-training timer, excludes evaluation";
   end
   assert(height(M)==1 && isfile(path)); B=load(path,'cpuNet','snaps','times','x','y','p','cfg','rmse'); assert(isequal(B.times(:),(0:5)')&&isequal(B.x,R.x)&&isequal(B.y,R.y));
   fprintf('%s %d %s\n',geom,seed,tag); Prov=[Prov;table(geom,seed,tag,string(path),'VariableNames',{'Geometry','Seed','Model','FinalPath'})];
   net=dlupdate(@gather,B.cpuNet); gridZ=[xy;ones(1,size(xy,2),'single')];
   infer(net,gridZ); infer(net,Z); tg=zeros(5,1); tq=tg;
   for j=1:5, t=tic; infer(net,gridZ); tg(j)=toc(t); t=tic; infer(net,Z); tq(j)=toc(t); end
   % Storage is raw numeric array payload, not compressed disk bytes.
   L=net.Learnables.Value; nparam=0; weightBytes=0; for j=1:numel(L), v=L{j}; if isa(v,'dlarray'), v=extractdata(v); end; nparam=nparam+numel(v); z=whos('v'); weightBytes=weightBytes+z.bytes; end
   warm=NaN; wp=fullfile(fileparts(path),'NAC_SharedWarmup.mat'); if isfile(wp)&&~isempty(whos('-file',wp,'warmSeconds')), Q=load(wp,'warmSeconds'); warm=Q.warmSeconds; end
   Cost=[Cost;table(geom,seed,tag,recorded,scope,warm,median(tg),median(tq),size(xy,2),size(Z,2),nparam,weightBytes,refBytes,'VariableNames',{'Geometry','Seed','Model','RecordedSeconds','TimingScope','SharedWarmupSeconds','CPUGridMedianSeconds','CPUQueryMedianSeconds','GridPoints','QueryPoints','Parameters','WeightPayloadBytes','SixReferenceSnapshotsBytes'})];
   Metrics=[Metrics;table(geom,seed,tag,M.FinalRMSE,M.FinalInterfaceRMSE,M.FinalAreaRelativeErrorPct,M.R2SlopeErrorPct,M.MeanTJAngleMAE,M.MeanTJPositionError,M.PDE_Uniform_RMSE,M.PDE_Interface_RMSE,'VariableNames',{'Geometry','Seed','Model','FinalRMSE','FinalInterfaceRMSE','AreaError','SlopeError','TJAngle','TJPosition','PDEUniform','PDEInterface'})];
   for k=1:6
    P=double(B.snaps{k}); F=refs{k}; D=(P-F).^2; assert(abs(sqrt(mean(D,'all'))-B.rmse(k))<1e-6);
    Q=sort(F,3,'descend'); im=Q(:,:,2)>=.1; tm=false(size(X));
    for s=1:2, tm=tm|hypot(X-J(k,s,1),Y-J(k,s,2))<=.06; end
    masks={~im&~tm,im&~tm,tm}; names=["Bulk","Interface_nonTJ","TJ_disk"]; assert(all(sum(cat(3,masks{:}),3)==1,'all')); ss=0;
    for j=1:3
     n=nnz(masks{j}); d=D(repmat(masks{j},1,1,3)); sse=sum(d); ss=ss+sse; rm=sqrt(sse/(3*n));
     Reg=[Reg;table(geom,seed,tag,k-1,names(j),n,rm,sse,sse/max(sum(D,'all'),eps),'VariableNames',{'Geometry','Seed','Model','Time','Region','GridPoints','RMSE','SSE','SSEFraction'})];
    end
    assert(abs(ss-sum(D,'all'))<1e-9*max(1,ss));
    for s=1:2
     side=2*s-3; [cx,cy,q]=junction(P,R.x,R.y,side,0,side*center,.25); xr=J(k,s,1); yr=J(k,s,2);
     for rad=radii
      pa=sectors(P,R.x,R.y,cx,cy,rad); ra=sectors(F,R.x,R.y,xr,yr,rad); ok=q<.015&&J(k,s,3)<.015&&all(isfinite(pa))&&all(isfinite(ra)); err=NaN; if ok, err=mean(abs(pa-ra)); end
      Ang=[Ang;table(geom,seed,tag,k-1,side,rad,err,ok,q,J(k,s,3),'VariableNames',{'Geometry','Seed','Model','Time','Side','Radius','AngleMAE','Valid','PredEqualPhaseResidual','RefEqualPhaseResidual'})];
     end
    end
   end
   writetable(Reg,fullfile(out,'E02_2_RegionalErrors.csv')); writetable(Ang,fullfile(out,'E02_3_RadiusDetails.csv')); writetable(Cost,fullfile(out,'E02_1_Cost.csv')); writetable(Metrics,fullfile(out,'E02_Metrics.csv')); writetable(Prov,fullfile(out,'E02_Provenance.csv'));
  end
 end
end
assert(height(Metrics)==18 && height(Reg)==324 && height(Ang)==864);
% Equal weight per training seed; aggregate positive-time TJ measurements within seed first.
Ang.Valid=double(Ang.Valid); A=groupsummary(Ang(Ang.Time>0,:),{'Geometry','Seed','Model','Radius'},{'mean','sum'},{'AngleMAE','Valid'}); assert(all(A.GroupCount==10));
for j=1:height(A), if A.sum_Valid(j)~=10, A.mean_AngleMAE(j)=NaN; end, end
for j=1:height(Metrics)
 q=A(A.Geometry==Metrics.Geometry(j)&A.Seed==Metrics.Seed(j)&A.Model==Metrics.Model(j)&abs(A.Radius-.06)<1e-9,:); assert(height(q)==1&&q.sum_Valid==10&&abs(q.mean_AngleMAE-Metrics.TJAngle(j))<.02,'Primary radius audit mismatch');
end
writetable(A,fullfile(out,'E02_3_RadiusBySeed.csv')); AS=groupsummary(A,{'Geometry','Model','Radius'},{'mean','std','min'},{'mean_AngleMAE','sum_Valid'}); writetable(AS,fullfile(out,'E02_3_RadiusSummary.csv'));
G=groupsummary(Reg,{'Geometry','Model','Time','Region'},{'mean','std'},{'RMSE','SSEFraction','GridPoints'}); writetable(G,fullfile(out,'E02_2_RegionalSummary.csv'));
P=groupsummary(Metrics,{'Geometry','Model'},{'mean','std'},{'FinalRMSE','TJPosition','TJAngle','AreaError'}); P.Nondominated=false(height(P),1);
for j=1:height(P), q=P.Geometry==P.Geometry(j); xx=P.mean_FinalRMSE; yy=P.mean_TJPosition; P.Nondominated(j)=~any(q&xx<=xx(j)&yy<=yy(j)&(xx<xx(j)|yy<yy(j))); end
writetable(P,fullfile(out,'E02_4_Pareto.csv'));
Corr=table(); for geom=["Circular","Elliptical"]
 Q=Metrics(Metrics.Geometry==geom,:); for x=["PDEUniform","PDEInterface"], for y=["FinalRMSE","FinalInterfaceRMSE","AreaError","SlopeError","TJAngle","TJPosition"]
  rho=corr(Q.(x),Q.(y),'Type','Spearman','Rows','complete'); Corr=[Corr;table(geom,x,y,height(Q),rho,'VariableNames',{'Geometry','Residual','PhysicalMetric','N','SpearmanRho'})];
 end, end
end
writetable(Corr,fullfile(out,'E02_5_ExploratoryCorrelations.csv')); disp(Cost); disp(AS); disp(P); disp(Corr);
% Publication candidates: final-region errors, radius sensitivity and Pareto means.
colors=[0 .35 .65;.82 .30 .08;.20 .55 .28]; f=figure('Color','w','Position',[100 100 1100 430]); tiledlayout(1,2); for geom=["Circular","Elliptical"], nexttile; hold on; for j=1:3, q=G(G.Geometry==geom&G.Model==tags(j)&G.Time==5,:); [~,idx]=ismember(["Bulk","Interface_nonTJ","TJ_disk"],q.Region); errorbar((1:3)+(j-2)*.12,q.mean_RMSE(idx),q.std_RMSE(idx),'o','Color',colors(j,:),'LineWidth',1.4); end; xticks(1:3); xticklabels({'Bulk','Interface','TJ disk'}); ylabel('Final regional RMSE'); title(geom); grid on; legend(strrep(tags,'_','-'),'Location','best'); end; savefigs(f,out,'E02_F1_RegionalErrors');
f=figure('Color','w','Position',[100 100 1100 430]); tiledlayout(1,2); for geom=["Circular","Elliptical"], nexttile; hold on; for j=1:3, q=sortrows(AS(AS.Geometry==geom&AS.Model==tags(j),:),'Radius'); v=q.mean_mean_AngleMAE; v(q.min_sum_Valid<10)=NaN; errorbar(q.Radius,v,q.std_mean_AngleMAE,'-o','Color',colors(j,:),'LineWidth',1.4); end; xlabel('Diagnostic radius'); ylabel('TJ angle MAE (deg)'); title(geom); grid on; legend(strrep(tags,'_','-'),'Location','best'); end; savefigs(f,out,'E02_F2_RadiusSensitivity');
f=figure('Color','w','Position',[100 100 1000 430]); tiledlayout(1,2); for geom=["Circular","Elliptical"], nexttile; hold on; for j=1:3, q=P(P.Geometry==geom&P.Model==tags(j),:); scatter(q.mean_FinalRMSE,q.mean_TJPosition,75,colors(j,:),'filled'); end; xlabel('Final field RMSE'); ylabel('Mean TJ position error'); title(geom); grid on; legend(strrep(tags,'_','-'),'Location','best'); end; savefigs(f,out,'E02_F3_Pareto');
fprintf('E02 COMPLETE: %s\n',out);
end
function P=infer(net,z)
P=zeros(3,size(z,2),'single'); for a=1:4096:size(z,2), id=a:min(a+4095,size(z,2)); P(:,id)=extractdata(predict(net,dlarray(z(:,id),'CB'))); end
end
function savefigs(f,out,n)
exportgraphics(f,fullfile(out,[n '.png']),'Resolution',600); exportgraphics(f,fullfile(out,[n '.pdf']),'ContentType','vector'); savefig(f,fullfile(out,[n '.fig']));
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

