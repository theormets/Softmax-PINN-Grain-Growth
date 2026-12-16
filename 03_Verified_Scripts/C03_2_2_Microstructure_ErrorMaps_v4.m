function C03_2_2_Microstructure_ErrorMaps_v4
% Read-only figure generation from verified final snapshots. Save in 03_Verified_Scripts.
w=fileparts(fileparts(mfilename('fullpath')));
assert(isfolder(fullfile(w,'05_Results')),'Place script in 03_Verified_Scripts');
A=fullfile(w,'04_Additional_Experiments'); R=fullfile(w,'05_Results');
C=load(fullfile(A,'B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat'),'p','x','y','times','result');
epath=fullfile(A,'E01_Elliptical_Benchmark','20261206_130942_125');
E=load(fullfile(epath,'NAC_Ellipse_Reference.mat'),'p','x','y','times','refs');
M=portable_readtable(fullfile(R,'B10_1_Final_Inventory','20261205_151456_064','Model_Inventory.csv'),'TextType','string');
assert(height(M)==19 && all(M.InventoryPass));
assert(C.p.L==5 && E.p.L==5 && abs(C.p.kappa-.0004)<1e-12 && abs(E.p.kappa-.0004)<1e-12);
assert(isequal(double(C.x),double(E.x)) && isequal(double(C.y),double(E.y)),'Grid mismatch');
x=C.x; y=C.y; ts=[0 1 3 5]; tags=["NAC_U","NAC_I","NAC_ITJ","NAC_A"]; names={'FDM','NAC-U','NAC-I','NAC-ITJ','NAC-A'};
D=cell(2,5,4); paths=strings(0,1); G=[]; Model=strings(0,1); Time=[]; RMSE=[]; Area=[];
for g=1:2
 if g==1, ref=C.result.snapshots; tt=C.times; nm=4; else, ref=E.refs; tt=E.times; nm=3; end
 for j=1:4, D{g,1,j}=at(ref,tt,ts(j)); end
 for i=1:nm
  if g==1
   q=M.Model==tags(i)&M.Horizon==5&M.Seed==2026; assert(nnz(q)==1); path=M.FinalPath(q);
  else
   path=fullfile(epath,'seed_2026',tags(i)+"_Final.mat");
  end
  paths(end+1,1)=string(path); B=load(path,'snaps','times','x','y');
  assert(isequal(double(B.x),double(x))&&isequal(double(B.y),double(y)));
  for j=1:4, D{g,i+1,j}=at(B.snaps,B.times,ts(j)); end
 end
 for i=1:nm+1
  for j=1:4
   U=D{g,i,j}; V=D{g,1,j}; [~,lab]=max(U,[],3);
   G(end+1,1)=g; Model(end+1,1)=string(names{i}); Time(end+1,1)=ts(j);
   RMSE(end+1,1)=sqrt(mean((U-V).^2,'all')); Area(end+1,1)=nnz(lab==1)*.0001;
  end
 end
end
assert(abs(Area(G==1 & Model=="FDM" & Time==5)-.2435)<1e-10);
assert(abs(Area(G==2 & Model=="FDM" & Time==5)-.2435)<1e-10);
for i=1:4
 v=RMSE(G==1 & Model==string(names{i+1}) & Time==5); target=[.01774 .01217 .01986 .01520]; assert(abs(v-target(i))<6e-6,'Circular RMSE mismatch');
end
out=fullfile(w,'06_Figures','C03_2_2_Microstructure_ErrorMaps_v4',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
writetable(table(G,Model,Time,RMSE,Area),fullfile(out,'Snapshot_Checks.csv')); writetable(table(paths),fullfile(out,'Model_Source_Paths.csv'));
colors=[240 180 75;145 185 215;168 205 166]/255;
showReferenceOverlay=true; % Set false for morphology without dashed reference outlines.
for g=1:2
 nr=6-g; W=1690; H=165+330*nr;
 f=figure('Visible','off','Color','w','Units','pixels','Position',[30 30 W H]);
 for i=1:nr
  for j=1:4
   ax=axes(f,'Position',[165+(j-1)*375, H-85-i*290-(i-1)*40, 290, 290]./[W H W H]); U=D{g,i,j}; [~,lab]=max(U,[],3);
   imagesc(ax,x,y,lab); colormap(ax,colors); clim(ax,[.5 3.5]); hold(ax,'on'); borders(ax,x,y,U,'k','-',1.3); setup(ax);
   if showReferenceOverlay && i>1, borders(ax,x,y,D{g,1,j},[.75 0 .45],'--',1.8); end
   xlim(ax,[-.5 .5]); ylim(ax,[-.5 .5]); xticks(ax,[-.5 0 .5]); yticks(ax,[-.5 0 .5]);
   if i==1, title(ax,sprintf('t = %g',ts(j)),'FontWeight','bold','FontSize',24); end
   if j==1, ylabel(ax,names{i},'FontSize',24,'FontWeight','bold'); else, ax.YTickLabel=[]; end
   if i<nr, ax.XTickLabel=[]; else, xlabel(ax,'x'); end
  end
 end
 if g==1, base='Fig05_Microstructure_Evolution'; else, base='FigS_Elliptical_Microstructure'; end
 exportall(f,out,base);
end
% Common linear scale across all seven final-time maps; no clipping.
mx=0; for g=1:2, for i=2:6-g, Z=sqrt(mean((D{g,i,4}-D{g,1,4}).^2,3)); mx=max(mx,max(Z,[],'all')); end; end
lim=ceil(mx*20)/20; assert(lim>0);
f=figure('Visible','off','Color','w','Units','pixels','Position',[30 30 1900 1100]);
for g=1:2
 for i=2:6-g
  j=i-1; ax=tile(f,2,4,g,j,.13,.055,.09,.12,.045,.15);
  Z=sqrt(mean((D{g,i,4}-D{g,1,4}).^2,3)); imagesc(ax,x,y,Z); colormap(ax,parula(256)); clim(ax,[0 lim]); hold(ax,'on'); borders(ax,x,y,D{g,1,4},'c','--'); setup(ax);
  title(ax,sprintf('(%c) %s',char(96+(g-1)*4+j),names{i}),'FontSize',22,'FontWeight','bold');
  xlabel(ax,'x'); if j==1, if g==1, ylabel(ax,'y'); text(ax,-.42,.5,'Circular','Units','normalized','Rotation',90,'HorizontalAlignment','center','FontName','Times New Roman','FontSize',23,'FontWeight','bold','Clipping','off'); else, ylabel(ax,'y'); text(ax,-.42,.5,'Elliptical','Units','normalized','Rotation',90,'HorizontalAlignment','center','FontName','Times New Roman','FontSize',23,'FontWeight','bold','Clipping','off'); end; else, ax.YTickLabel=[]; end
 end
end
ax=tile(f,2,4,2,4,.12,.04,.10,.12,.045,.12); axis(ax,'off'); colormap(ax,parula(256)); clim(ax,[0 lim]); cb=colorbar(ax); cb.Position=[.845 .155 .023 .29]; cb.AxisLocation='out'; cb.Location='eastoutside'; cb.Position=[.845 .155 .023 .29]; cb.FontName='Times New Roman'; cb.FontSize=20; cb.Label.String='Local phase-wise RMS error';
exportall(f,out,'Fig05b_Spatial_RMSE_Maps');
fid=fopen(fullfile(out,'Figure_Notes.txt'),'w'); fprintf(fid,'Seed 2026; T=5; saved fields only. Shared error scale [0, %.17g]. Cyan dashed contours = reference dominant-phase boundaries. G=1 circular, G=2 elliptical. Morphology display: [-0.5,0.5]^2; error maps: [-1,1]^2. Dashed dark-magenta reference overlay enabled: %d.\n',lim,showReferenceOverlay); fclose(fid);
fprintf('Completed: %s\n',out);
end
function U=at(sn,t,ti)
k=find(abs(double(t)-ti)<1e-8); assert(isscalar(k)); U=double(sn{k}); assert(isequal(size(U),[201 201 3])&&all(isfinite(U),'all')); assert(max(abs(sum(U,3)-1),[],'all')<1e-5);
end
function ax=tile(f,nr,nc,i,j,l,r,t,b,gx,gy)
a=(1-l-r-(nc-1)*gx)/nc; h=(1-t-b-(nr-1)*gy)/nr; ax=axes(f,'Position',[l+(j-1)*(a+gx),1-t-i*h-(i-1)*gy,a,h]);
end
function setup(ax)
axis(ax,'image'); axis(ax,'xy'); xlim(ax,[-1 1]); ylim(ax,[-1 1]); xticks(ax,[-1 0 1]); yticks(ax,[-1 0 1]); set(ax,'FontName','Times New Roman','FontSize',20,'LineWidth',1,'Box','on','TickDir','out','Layer','top');
end
function borders(ax,x,y,U,c,ls,lw)
if nargin<7, lw=1.1; end
[~,lab]=max(U,[],3); for q=1:2, contour(ax,x,y,double(lab==q),[.5 .5],'Color',c,'LineStyle',ls,'LineWidth',lw); end
end
function exportall(f,out,base)
drawnow; exportgraphics(f,fullfile(out,[base '.pdf']),'ContentType','vector'); exportgraphics(f,fullfile(out,[base '.png']),'Resolution',600); exportgraphics(f,fullfile(out,[base '.tiff']),'Resolution',600); savefig(f,fullfile(out,[base '.fig']));
end
