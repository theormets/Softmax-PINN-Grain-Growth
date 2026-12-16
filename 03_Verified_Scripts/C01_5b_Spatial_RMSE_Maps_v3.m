function C01_5b_Spatial_RMSE_Maps_v3
% Spatial phase-wise RMS error; no retraining. Uses audited saved snapshots.
work=fileparts(fileparts(mfilename('fullpath')));
R=fullfile(work,'05_Results'); A=fullfile(work,'04_Additional_Experiments');
inv=fullfile(R,'B10_1_Final_Inventory','20261205_151456_064','Model_Inventory.csv');
met=fullfile(R,'B10_2_Independent_Reevaluation','20261205_151841_557','All_TimeMetrics.csv');
ref=fullfile(A,'B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat');
M=portable_readtable(inv,'TextType','string'); V=portable_readtable(met,'TextType','string'); S=load(ref,'x','y','times','result');
assert(height(M)==19 && all(M.InventoryPass));
T=5; seed=2026; ts=[0 1 3 5]; tags=["NAC_U","NAC_I","NAC_ITJ","NAC_A"];
font='Times New Roman'; if ~any(strcmpi(listfonts,font)), font='Liberation Serif'; end
fs=20; dpi=600; E=cell(4,4); refs=cell(1,4); rows=table(); paths=string({inv;met;ref});
for j=1:4
 k=find(abs(S.times-ts(j))<1e-8); assert(isscalar(k)); refs{j}=double(S.result.snapshots{k});
end
for i=1:4
 q=M(M.Model==tags(i)&M.Horizon==T&M.Seed==seed,:); assert(height(q)==1); paths(end+1,1)=q.FinalPath; B=load(q.FinalPath,'x','y','times','snaps'); assert(isequal(B.x,S.x)&&isequal(B.y,S.y));
 for j=1:4
  k=find(abs(B.times-ts(j))<1e-8); assert(isscalar(k)); P=double(B.snaps{k}); F=refs{j}; assert(isequal(size(P),size(F))&&all(isfinite(P),'all'));
  D=P-F; E{i,j}=sqrt(mean(D.^2,3)); r=sqrt(mean(E{i,j}.^2,'all')); Z=sort(F,3,'descend'); mask=Z(:,:,2)>=.1; ri=sqrt(mean(E{i,j}(mask).^2));
  v=V(V.Model==tags(i)&V.Horizon==T&V.Seed==seed&V.Time==ts(j),:); assert(height(v)==1); assert(abs(r-v.RMSE)<1e-6 && abs(ri-v.InterfaceRMSE)<1e-6,'Verified metric mismatch');
  rows=[rows;table(tags(i),T,seed,ts(j),r,ri,max(E{i,j},[],'all'),v.RMSE,v.InterfaceRMSE,'VariableNames',{'Model','Horizon','Seed','Time','FieldRMSE','InterfaceRMSE','MaxLocalRMS','VerifiedRMSE','VerifiedInterfaceRMSE'})];
 end
end
mx=max(cellfun(@(x)max(x,[],'all'),E),[],'all'); assert(mx>0); % no clipping or per-panel rescaling
out=fullfile(work,'06_Figures','C01_5b_Spatial_RMSE_Maps_v3',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
f=figure('Color','w','Units','pixels','Position',[30 30 1700 1600],'Visible','off','InvertHardcopy','off');
% Explicit square plot areas, generous margins and separate colour scale.
for i=1:4
 for j=1:4
  ax=axes(f,'Position',[.075+(j-1)*.208,.755-(i-1)*.218,.195,.207]);
  imagesc(ax,S.x,S.y,E{i,j}); axis(ax,'xy'); axis(ax,'image'); clim(ax,[0 mx]); colormap(ax,hot(256)); hold(ax,'on');
  [~,L]=max(refs{j},[],3); for k=1:2, contour(ax,S.x,S.y,double(L==k),[.5 .5],'Color',[.25 .7 .95],'LineStyle','--','LineWidth',1.1); end
  set(ax,'FontName',font,'FontSize',fs,'FontWeight','bold','LineWidth',1.3,'TickDir','out','Box','on','Layer','top','XTick',[-1 0 1],'YTick',[-1 0 1]); xlim(ax,[-1 1]); ylim(ax,[-1 1]);
  if i==1, text(ax,.5,1.075,sprintf('t = %g',ts(j)),'Units','normalized','HorizontalAlignment','center','FontSize',fs+2,'FontWeight','bold','Clipping','off'); end
  if j==1
   ylabel(ax,replace(tags(i),'_','-'),'Interpreter','none','FontSize',fs+2,'FontWeight','bold');
   yl={'-1','0','1'}; if i<4, yl{1}=''; end; if i>1, yl{3}=''; end; ax.YTickLabel=yl;
  else, ax.YTickLabel=[]; end
  if i==4
   xlabel(ax,'x','FontSize',fs+2,'FontWeight','bold');
   xl={'-1','0','1'}; if j>1, xl{1}=''; end; if j<4, xl{3}=''; end; ax.XTickLabel=xl;
  else, ax.XTickLabel=[]; end
 end
end
c=axes(f,'Position',[.925 .28 .016 .45]); cv=linspace(0,mx,256)'; imagesc(c,[0 1],cv,repmat(cv,1,2)); colormap(c,hot(256)); clim(c,[0 mx]); set(c,'YDir','normal','XTick',[],'YAxisLocation','right','YTick',linspace(0,mx,5),'FontName',font,'FontSize',fs-3,'FontWeight','bold','Box','on'); ytickformat(c,'%.3f'); ylim(c,[0 mx]); text(c,.5,1.06,'e','Units','normalized','FontSize',fs+2,'FontWeight','bold','HorizontalAlignment','center','Clipping','off');
annotation(f,'textbox',[.075 .015 .79 .034],'String','Dashed cyan: FDM dominant-phase boundaries','EdgeColor','none','HorizontalAlignment','center','FontName',font,'FontSize',fs-2,'FontWeight','bold');
base=fullfile(out,'Fig05b_Spatial_RMSE_Maps'); drawnow; savefig(f,[base '.fig']); set(f,'PaperPositionMode','auto'); print(f,[base '.png'],'-dpng',sprintf('-r%d',dpi),'-opengl'); exportgraphics(f,[base '.pdf'],'ContentType','image','Resolution',dpi,'BackgroundColor','white'); im=imread([base '.png']); imwrite(im,[base '.tiff'],'Compression','lzw','Resolution',dpi); close(f);
writetable(rows,fullfile(out,'Map_Metric_Verification.csv')); writetable(table(unique(paths),'VariableNames',{'SourcePath'}),fullfile(out,'Source_Files.csv')); save(fullfile(out,'Spatial_Error_Fields.mat'),'E','refs','ts','tags','mx','T','seed','rows');
fid=fopen(fullfile(out,'Figure_Notes.txt'),'w'); fprintf(fid,'Local phase-wise RMS = sqrt(mean((PINN-FDM).^2,3)). Global RMSE = sqrt(mean(local RMS.^2,all)). Common linear scale [0, %.16g], no clipping. Seed 2026, T=5. Dashed cyan: FDM dominant-phase boundaries. All 16 maps verified against B10.2 global and interface RMSE.\n',mx); fclose(fid);
fprintf('16 spatial maps verified. Common maximum %.8g. Output: %s\n',mx,out);
end
