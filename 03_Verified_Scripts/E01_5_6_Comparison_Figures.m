function E01_5_6_Comparison_Figures
% Read-only postprocessing of verified circular and elliptical results.
% Save in 03_Verified_Scripts. No GPU or training required.
root=fileparts(fileparts(mfilename('fullpath')));
cdir=fullfile(root,'05_Results','B10_3_Consolidated_Tables','20261205_152307_039');
e=fullfile(root,'05_Results','E01_Elliptical_Benchmark','E01_3_Audit_20261207_100713_265');
b=fullfile(root,'04_Additional_Experiments','E01_Elliptical_Benchmark');
old=fullfile(b,'20261206_130942_125'); new=fullfile(b,'20261206_201449_647');
out=fullfile(root,'06_Figures','E01_5_6_Comparison',['run_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
assert(~isfolder(out)); mkdir(out); diary(fullfile(out,'E01_5_6_Report.txt')); cleanup=onCleanup(@()diary('off')); %#ok<NASGU>
models=["NAC_U","NAC_I","NAC_ITJ"]; geoms=["Circular","Elliptical"]; seeds=2026:2028;
metrics=["FinalRMSE","FinalInterfaceRMSE","FinalAreaRelativeErrorPct","R2SlopeErrorPct","MeanTJAngleMAE","MeanTJPositionError"];
labels={'Final field RMSE','Final interface RMSE','Final area error (%)','R_{eq}^2 slope error (%)','TJ angle MAE (deg)','TJ position error'};
C=readtable(fullfile(cdir,'T5_IndividualSeeds.csv'),'TextType','string'); E=readtable(fullfile(e,'E01_3_Verified_IndividualSeeds.csv'),'TextType','string');
C=C(ismember(C.Model,models)&C.Horizon==5,:); assert(height(C)==9&&height(E)==9);
assert(all(flag(C.AuditPass))&&all(flag(E.AuditPass))); assert(all(C.ValidTJCount==10)&&all(E.ValidTJCount==10));
T=table(); S=table(); P=table(); Q=table(); values=nan(2,3,3,6);
for g=1:2
 if g==1, A=C; else, A=E; end
 for m=1:3
  for s=1:3
   Z=A(A.Model==models(m)&A.Seed==seeds(s),:); assert(height(Z)==1);
   for k=1:6
    v=Z.(metrics(k)); assert(isfinite(v)&&v>=0); values(g,m,s,k)=v;
    T=[T;table(geoms(g),models(m),seeds(s),metrics(k),v,'VariableNames',{'Geometry','Model','Seed','Metric','Value'})];
   end
  end
  for k=1:6
   v=reshape(values(g,m,:,k),[],1);
   S=[S;table(geoms(g),models(m),metrics(k),numel(v),mean(v),std(v),min(v),max(v),'VariableNames',{'Geometry','Model','Metric','N','Mean','SampleSD','Min','Max'})];
  end
 end
 for pair=[1 2;2 3]'
  i=pair(1); j=pair(2);
  for k=1:6
   u=reshape(values(g,i,:,k),[],1); v=reshape(values(g,j,:,k),[],1); assert(all(u>0)); r=100*(u-v)./u;
   for s=1:3
    P=[P;table(geoms(g),models(i),models(j),seeds(s),metrics(k),u(s),v(s),r(s),'VariableNames',{'Geometry','Baseline','Comparison','Seed','Metric','BaselineValue','ComparisonValue','ReductionPct'})];
   end
   Q=[Q;table(geoms(g),models(i),models(j),metrics(k),100*(mean(u)-mean(v))/mean(u),mean(r),std(r),nnz(v<u),'VariableNames',{'Geometry','Baseline','Comparison','Metric','ReductionOfMeansPct','MeanPairedReductionPct','SDPairedReductionPct','ImprovedSeeds'})];
  end
 end
end
writetable(T,fullfile(out,'E01_Comparison_Individual.csv')); writetable(S,fullfile(out,'E01_Comparison_MeanSD.csv')); writetable(P,fullfile(out,'E01_Comparison_PairedSeeds.csv')); writetable(Q,fullfile(out,'E01_Comparison_Effects.csv')); disp(S); disp(Q);
% Figure 1: preselected seed 2026, not selected by performance.
R=load(fullfile(old,'NAC_Ellipse_Reference.mat'),'refs','x','y','times','F'); assert(isequal(R.times(:),(0:5)'));
colors=[.91 .70 .40;.57 .73 .82;.66 .80 .65]; names={'FDM','NAC-U','NAC-I','NAC-ITJ'};
f=figure('Visible','off','Color','w','Position',[100 100 1200 1050]); tiledlayout(4,4,'TileSpacing','compact','Padding','compact');
for m=1:4
 if m==1, sn=R.refs; else, B=load(fullfile(old,'seed_2026',models(m-1)+"_Final.mat"),'snaps','times'); assert(isequal(B.times,R.times)); sn=B.snaps; end
 for t=[0 1 3 5]
  ax=nexttile; [~,lab]=max(sn{t+1},[],3); imagesc(ax,R.x,R.y,lab); axis(ax,'image'); axis(ax,'xy'); clim(ax,[1 3]); colormap(ax,colors); set(ax,'XTick',[-1 0 1],'YTick',[-1 0 1]); style(ax);
  if m==1, title(ax,sprintf('t = %d',t)); end
  if t==0, ylabel(ax,names{m},'FontWeight','bold'); else, ax.YTickLabel=[]; end
  if m~=4, ax.XTickLabel=[]; else, xlabel(ax,'x'); end
 end
end
savefigs(f,out,'E01_F1_Microstructure_seed2026');
% Figure 2: all three seeds, mean and sample SD; TJ averages over both sides.
D=readtable(fullfile(e,'E01_3_Physical.csv'),'TextType','string'); assert(height(D)==108&&all(flag(D.Valid)));
assert(height(unique(D(:,{'Seed','Model','Time','Side'})))==108);
W=table(); Y=nan(3,3,6,4);
for m=1:3
 for s=1:3
  for t=0:5
   z=D(D.Model==models(m)&D.Seed==seeds(s)&D.Time==t,:); assert(height(z)==2&&isequal(sort(z.Side),[-1;1])); assert(abs(diff(z.Area))<1e-12);
   a=z.Area(1); assert(abs(diff(z.RMSE))<1e-12); r=[a,a/pi,mean(z.TJAngleMAE),mean(z.TJPositionError)]; Y(m,s,t+1,:)=reshape(r,1,1,1,4);
   W=[W;table(models(m),seeds(s),t,r(1),r(2),r(3),r(4),'VariableNames',{'Model','Seed','Time','Area','R2','TJAngleMAE','TJPositionError'})];
  end
 end
end
writetable(W,fullfile(out,'E01_F2_TimeSeries.csv'));
cl=[0 .35 .65;.85 .33 .10;.25 .60 .32]; marks={'o','s','^'}; yl={'Central grain area','R_{eq}^2','TJ angle MAE (deg)','TJ position error'};
f=figure('Visible','off','Color','w','Position',[100 100 1100 800]); tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
for k=1:4
 ax=nexttile; hold(ax,'on'); if k<=2, q=R.F.Area; if k==2,q=q/pi;end; plot(ax,R.times,q,'k--','LineWidth',1.8,'DisplayName','FDM'); end
 for m=1:3
  v=reshape(Y(m,:,:,k),3,6); errorbar(ax,0:5,mean(v,1),std(v,0,1),['-' marks{m}],'Color',cl(m,:),'LineWidth',1.5,'MarkerSize',5,'DisplayName',names{m+1});
 end
 xlabel(ax,'Time'); ylabel(ax,yl{k}); title(ax,sprintf('(%c)',char(96+k))); style(ax); grid(ax,'on'); if k==1||k==3,legend(ax,'Location','best','Box','off');end
end
savefigs(f,out,'E01_F2_Physical_Evolution');
% Figure 3: separate geometry positions, individual seeds plus mean +/- SD.
f=figure('Visible','off','Color','w','Position',[100 100 1250 850]); tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
for k=1:6
 ax=nexttile; hold(ax,'on');
 for g=1:2
  for m=1:3
   v=reshape(values(g,m,:,k),3,1); x=1+(g-1)*3.8+(m-1); scatter(ax,x+[-.12 0 .12]',v,30,cl(m,:),'filled','HandleVisibility','off');
   errorbar(ax,x,mean(v),std(v),'d','Color',cl(m,:),'MarkerFaceColor','w','LineWidth',1.4,'MarkerSize',7,'HandleVisibility','off');
  end
 end
 xticks(ax,[1 2 3 4.8 5.8 6.8]); xticklabels(ax,{'U','I','ITJ','U','I','ITJ'}); xlim(ax,[.5 7.3]); xlabel(ax,'Circular                 Elliptical'); ylabel(ax,labels{k}); title(ax,sprintf('(%c)',char(96+k))); style(ax); grid(ax,'on');
end
savefigs(f,out,'E01_F3_Geometry_Comparison');
% Preserve source references and convergence data, without modifying inputs.
copyfile(fullfile(e,'E01_4_FDM_TJ_Refinement.csv'),out); copyfile(fullfile(old,'E01_FDM_Convergence.csv'),out);
fid=fopen(fullfile(out,'Source_Provenance.txt'),'w'); assert(fid>0); fprintf(fid,'Circular: %s\nElliptical audit: %s\nReference/seed 2026: %s\nOther seeds: %s\n',cdir,e,old,new); fclose(fid);
fprintf('E01_5_6 COMPLETE: %s\n',out);
end
function z=flag(v)
if isnumeric(v)||islogical(v), z=v==1; else, z=ismember(lower(string(v)),["true","1"]); end
end
function style(ax)
set(ax,'FontName','Times New Roman','FontSize',13,'FontWeight','bold','LineWidth',1,'Box','on','TickDir','out');
end
function savefigs(f,out,name)
exportgraphics(f,fullfile(out,[name '.png']),'Resolution',600); exportgraphics(f,fullfile(out,[name '.pdf']),'ContentType','vector'); savefig(f,fullfile(out,[name '.fig'])); close(f);
end
