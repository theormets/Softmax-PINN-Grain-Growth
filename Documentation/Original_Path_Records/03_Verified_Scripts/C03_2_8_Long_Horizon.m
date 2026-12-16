function C03_2_8_Long_Horizon
% Replot verified circular horizon results; no training or simulation.
work='/data/SG/matlab_results/PFM_matlab/NN/GPU_based/3_phase/Uniform_vs_biased_coll/publish_code/AC_PINN_2026_Verified_Work';
R=fullfile(work,'05_Results'); A=fullfile(work,'04_Additional_Experiments');
pTab=fullfile(R,'B10_3_Consolidated_Tables','20261205_152307_039','Horizon_Comparison.csv');
pPhys=fullfile(R,'B10_5_Final_Physical_Validation','20261205_153353_104','Physical_Summary.csv');
pInv=fullfile(R,'B10_1_Final_Inventory','20261205_151456_064','Model_Inventory.csv');
pRef=fullfile(A,'B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat');
C=readtable(pTab,'TextType','string'); P=readtable(pPhys,'TextType','string'); M=readtable(pInv,'TextType','string'); S=load(pRef,'p','x','y','times','result');
assert(height(M)==19 && all(M.InventoryPass));
assert(S.p.L==5 && abs(S.p.kappa-.0004)<1e-12 && S.p.alpha_t==1);
models=["NAC_U","NAC_I"]; cols={'FinalRMSE','FinalAreaRelativeErrorPct','FinalSymmetryYRMSE'};
Y=zeros(3,2,3); H=[5;10;20]; paths=strings(2,1);
for j=1:2
 for k=1:3
  if k==3, D=P; else, D=C; end
  q=sortrows(D(D.Model==models(j) & D.Seed==2026 & ismember(D.Horizon,H),:),'Horizon');
  assert(isequal(q.Horizon,H)); Y(:,j,k)=q.(cols{k});
 end
 q=M.Model==models(j) & M.Horizon==20 & M.Seed==2026; assert(nnz(q)==1); paths(j)=M.FinalPath(q);
end
assert(all(isfinite(Y),'all') && all(Y>=0,'all'));
assert(max(abs(Y(3,:,1)-[.09208 .11476]))<1e-5);
assert(max(abs(Y(3,:,3)-[.02472 .17215]))<1e-5);
k=find(abs(S.times-20)<1e-8); assert(isscalar(k)); E=cell(1,3); E{1}=double(S.result.snapshots{k});
for j=1:2
 B=load(paths(j),'snaps','times','x','y'); assert(isequal(B.x,S.x)&&isequal(B.y,S.y)); k=find(abs(B.times-20)<1e-8); assert(isscalar(k)); E{j+1}=double(B.snaps{k});
end
areas=zeros(3,1); lab=cell(1,3);
for j=1:3
 assert(isequal(size(E{j}),[201 201 3]) && all(isfinite(E{j}),'all')); [~,lab{j}]=max(E{j},[],3); areas(j)=nnz(lab{j}==1)*S.p.dx*S.p.dy;
end
assert(max(abs(areas-[.1137;.2141;.2001]))<5.1e-5,'Area mismatch');
out=fullfile(work,'06_Figures','C03_2_8_Long_Horizon',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
f=figure('Color','w','Units','pixels','Position',[30 30 2100 1450],'InvertHardcopy','off');
colors=[.12 .36 .66;.10 .53 .29]; phaseColors=[240 180 75;145 185 215;168 205 166]/255;
xx=[.075 .39 .705]; labels={'Final field RMSE','Final area error (%)','Reflection-symmetry RMSE'};
for k=1:3
 ax=axes(f,'Position',[xx(k) .585 .25 .335]); hold(ax,'on');
 plot(ax,H,Y(:,1,k),'--o','Color',colors(1,:),'LineWidth',2.8,'MarkerSize',8);
 plot(ax,H,Y(:,2,k),'-s','Color',colors(2,:),'LineWidth',2.8,'MarkerSize',8);
 set(ax,'FontName','Times New Roman','FontSize',21,'LineWidth',1,'Box','on','TickDir','out');
 xlim(ax,[4 21]); xticks(ax,H); ylim(ax,[0 max(Y(:,:,k),[],'all')*1.18]); xlabel(ax,'Training horizon'); ylabel(ax,labels{k}); title(ax,sprintf('(%c)',96+k),'FontWeight','bold');
end
names={'FDM','NAC-U','NAC-I'};
for j=1:3
 ax=axes(f,'Position',[xx(j) .115 .25 .345]); imagesc(ax,S.x,S.y,lab{j}); hold(ax,'on'); colormap(ax,phaseColors); clim(ax,[.5 3.5]); axis(ax,'xy'); axis(ax,'image'); xlim(ax,[-1 1]); ylim(ax,[-1 1]); xticks(ax,[-1 0 1]); yticks(ax,[-1 0 1]);
 for q=1:2, contour(ax,S.x,S.y,double(lab{j}==q),[.5 .5],'k','LineWidth',1.3); end
 set(ax,'FontName','Times New Roman','FontSize',21,'LineWidth',1,'Box','on','TickDir','out'); xlabel(ax,'x'); ylabel(ax,'y'); title(ax,sprintf('(%c) %s, t = 20',99+j,names{j}),'FontWeight','bold');
end
ax=axes(f,'Position',[.24 .015 .52 .045],'Visible','off'); hold(ax,'on'); xlim(ax,[0 1]); ylim(ax,[0 1]);
plot(ax,[.05 .16],[.5 .5],'--o','Color',colors(1,:),'LineWidth',2.8,'MarkerSize',8); text(ax,.18,.5,'NAC-U','FontName','Times New Roman','FontSize',22);
plot(ax,[.55 .66],[.5 .5],'-s','Color',colors(2,:),'LineWidth',2.8,'MarkerSize',8); text(ax,.68,.5,'NAC-I','FontName','Times New Roman','FontSize',22);
base=fullfile(out,'Fig12_Long_Horizon'); drawnow;
exportgraphics(f,[base '.pdf'],'ContentType','vector'); exportgraphics(f,[base '.png'],'Resolution',600); exportgraphics(f,[base '.tiff'],'Resolution',600); savefig(f,[base '.fig']);
T=table(repelem(H,2),repmat(models(:),3,1),reshape(Y(:,:,1).',[],1),reshape(Y(:,:,2).',[],1),reshape(Y(:,:,3).',[],1),'VariableNames',{'Horizon','Model','FinalRMSE','FinalAreaRelativeErrorPct','FinalSymmetryYRMSE'}); writetable(T,fullfile(out,'Horizon_Plot_Data.csv'));
writetable(table(string(names(:)),areas,'VariableNames',{'Model','FinalArea'}),fullfile(out,'Final_Areas.csv'));
writelines([string(pTab);string(pPhys);string(pInv);string(pRef);paths],fullfile(out,'Source_Paths.txt'));
fprintf('Saved figures to %s\n',out);
end
