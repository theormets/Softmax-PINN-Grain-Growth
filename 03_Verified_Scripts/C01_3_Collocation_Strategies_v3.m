function C01_3_Collocation_Strategies_v3
% Figure 3 only. v3: aligned rows, right-hand legend, increased row spacing. Save in AC_PINN_2026_Verified_Work/03_Verified_Scripts.
% No training, simulation, or modification of existing data.
work=fileparts(fileparts(mfilename('fullpath')));
A=fullfile(work,'04_Additional_Experiments'); R=fullfile(work,'05_Results');
cPath=fullfile(A,'B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat');
ePath=fullfile(A,'E01_Elliptical_Benchmark','20261206_130942_125','NAC_Ellipse_Reference.mat');
iPath=fullfile(R,'B10_1_Final_Inventory','20261205_151456_064','Model_Inventory.csv');
assert(isfile(cPath)&&isfile(ePath)&&isfile(iPath),'Missing reference or inventory; inspect source paths.');
M=portable_readtable(iPath,'TextType','string'); idx=M.Model=="NAC_A" & M.Horizon==5 & M.Seed==2026;
assert(nnz(idx)==1 && M.InventoryPass(idx),'Invalid adaptive model inventory');
pPath=fullfile(fileparts(M.FinalPath(idx)),'AdaptivePool_epoch_03901.mat');
assert(isfile(pPath),'Missing archived adaptive pool: %s',pPath);
C=load(cPath,'p','x','y','times','result'); E=load(ePath,'p','x','y','times','refs');
for S={C,E}
 p=S{1}.p; assert(p.A==1 && p.B==1 && p.L==5 && p.alpha_t==1 && abs(p.kappa-.0004)<1e-12 && abs(p.delta-.04)<1e-12 && abs(p.radius0-.3)<1e-12);
 assert(numel(S{1}.x)==201 && numel(S{1}.y)==201);
end
assert(abs(E.p.a-.36)<1e-12 && abs(E.p.b-.25)<1e-12);
[dc,kc]=min(abs(C.times)); [de,ke]=min(abs(E.times)); assert(dc<1e-12 && de<1e-12);
[~,ka]=min(abs(C.times-1.25)); contourTime=C.times(ka);
fields={double(C.result.snapshots{kc}),double(E.refs{ke}),double(C.result.snapshots{ka})};
for k=1:3
 F=fields{k}; assert(isequal(size(F),[201 201 3]) && all(isfinite(F),'all') && max(abs(sum(F,3)-1),[],'all')<2e-7);
end
% Reproduce the original master's rounded 410-point illustrations.
% Static samples are spatial projections, not historical training batches.
old=rng; restore=onCleanup(@()rng(old)); rng(2026,'twister');
D=cell(7,3);
for g=1:2
 r=.3; w=.08; if g==1, a=r; b=r; else, a=E.p.a; b=E.p.b; end
 U=2*rand(2,4096)-1; phi=2*pi*rand(1,2048); xi=w*(2*rand(1,2048)-1);
 if g==1
  I=[(r+xi).*cos(phi);(r+xi).*sin(phi)];
 else
  nx=cos(phi)/a; ny=sin(phi)/b; nn=hypot(nx,ny);
  I=[a*cos(phi)+xi.*nx./nn;b*sin(phi)+xi.*ny./nn];
 end
 V=[w*(2*rand(1,410)-1);(b+(1-b)*rand(1,410)).*(2*(rand(1,410)>.5)-1)];
 phi=2*pi*rand(1,819); rho=.08*sqrt(rand(1,819)); y0=b*(1+.04/r*atanh(1/3));
 J=[rho.*cos(phi);rho.*sin(phi)+y0*(2*(rand(1,819)>.5)-1)];
 q=1+4*(g-1); D(q,:)={U(:,1:410),[],[]};
 D(q+1,:)={U(:,1:164),[I(:,1:205) V(:,1:41)],[]};
 D(q+2,:)={U(:,1:164),[I(:,1:123) V(:,1:41)],J(:,1:82)};
end
% Archived final refresh: reproduce master draw algorithm across all bins.
P=load(pPath,'pool','weightsI','weightsTJ'); z=double(P.pool);
wi=double(P.weightsI(:)'); wt=double(P.weightsTJ(:)');
assert(isequal(size(z),[3 81920]) && numel(wi)==81920 && numel(wt)==81920);
assert(all(isfinite(z),'all')&&all(isfinite(wi))&&all(isfinite(wt))&&all(wi>=0)&&all(wt>=0));
rng(100000+2026+3901,'twister'); ii=[]; jj=[];
for bin=1:10
 ids=(bin-1)*8192+(1:8192); ni=163+(bin<=9); nt=81+(bin<=9);
 [~,ix]=mink(-log(max(rand(1,8192),realmin))./max(wi(ids),1e-8),ni);
 key=-log(max(rand(1,8192),realmin))./max(wt(ids),1e-8); key(ix)=inf;
 [~,jx]=mink(key,nt); ii=[ii ids(ix)]; jj=[jj ids(jx)]; %#ok<AGROW>
end
assert(numel(ii)==1639 && numel(jj)==819 && isempty(intersect(ii,jj)));
% Bin 3 is t=1--1.5 for T=5. Use archived bin membership.
ids=2*8192+(1:8192); ii=ii(ismember(ii,ids)); jj=jj(ismember(jj,ids));
assert(numel(ii)==164 && numel(jj)==82 && all(z(3,[ii jj])>=.2-1e-7 & z(3,[ii jj])<=.3+1e-7));
D(4,:)={2*rand(2,164)-1,z(1:2,ii),z(1:2,jj)};
counts=cellfun(@(q)size(q,2),D); assert(all(sum(counts,2)==410));
for k=1:numel(D), assert(all(isfinite(D{k}),'all')&&all(abs(D{k})<=1,'all')); end
out=fullfile(work,'06_Figures','C01_3_Collocation_Strategies_v3',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
font='Times New Roman'; if ~any(strcmpi(listfonts,font)), font='Liberation Serif'; end
fs=23; labelFS=25; dpi=600; markerArea=18;
colors=[.12 .39 .70;.12 .55 .29;.52 .27 .65];
W=2200; H=1320; side=425; xx=[155 680 1205 1730]; yy=[795 145];
f=figure('Color','w','Units','pixels','Position',[30 30 W H],'InvertHardcopy','off','Name','Figure 3: collocation strategies');
labels={'NAC-U','NAC-I','NAC-ITJ','NAC-A','NAC-U','NAC-I','NAC-ITJ'};
for k=1:7
 row=1+(k>4); col=k-4*(row-1);
 xpos=xx(col);
 ax=axes(f,'Position',[xpos yy(row) side side]./[W H W H]); hold(ax,'on');
 if k==4, F=fields{3}; x=C.x; y=C.y; elseif row==1, F=fields{1}; x=C.x; y=C.y; else, F=fields{2}; x=E.x; y=E.y; end
 [~,lab]=max(F,[],3); for ph=1:2, contour(ax,x,y,double(lab==ph),[.5 .5],'k','LineWidth',1.45,'HandleVisibility','off'); end
 for j=1:3
  q=D{k,j}; if isempty(q), continue; end
  scatter(ax,q(1,:),q(2,:),markerArea,colors(j,:),'filled','MarkerEdgeColor','none');
  writetable(array2table(q','VariableNames',{'x','y'}),fullfile(out,sprintf('Panel%d_Group%d.csv',k,j)));
 end
 axis(ax,'equal'); xlim(ax,[-1 1]); ylim(ax,[-1 1]); xticks(ax,[-1 0 1]); yticks(ax,[-1 0 1]);
 set(ax,'FontName',font,'FontSize',fs,'FontWeight','bold','LineWidth',1.7,'TickDir','out','Box','on','Layer','top');
 xlabel(ax,'x','FontSize',labelFS); ylabel(ax,'y','FontSize',labelFS);
 text(ax,0,1.075,sprintf('(%c)',96+k),'Units','normalized','FontName',font,'FontSize',labelFS,'FontWeight','bold','Clipping','off');
 text(ax,.5,1.075,labels{k},'Units','normalized','HorizontalAlignment','center','FontName',font,'FontSize',labelFS,'FontWeight','bold','Clipping','off');
end
rowLabels={'Circular','Elliptical'};
for row=1:2
 ra=axes(f,'Position',[.008 (yy(row)+side/2-80)/H .035 160/H],'Visible','off');
 text(ra,.5,.5,rowLabels{row},'Rotation',90,'FontName',font,'FontSize',labelFS,'FontWeight','bold','HorizontalAlignment','center','VerticalAlignment','middle','Clipping','off');
end
% Shared vertical legend in the unused fourth-column space of row 2.
% No eighth data panel and no overlapping bottom-axis labels.
lax=axes(f,'Position',[xx(4) yy(2) side side]./[W H W H], ...
    'Visible','off','XLim',[0 1],'YLim',[0 1]); hold(lax,'on');
lg={'Uniform','Interface','TJ'}; yLeg=[.70 .50 .30];
for j=1:3
 scatter(lax,.18,yLeg(j),70,colors(j,:),'filled','MarkerEdgeColor','none');
 text(lax,.28,yLeg(j),lg{j},'FontName',font,'FontSize',labelFS, ...
     'FontWeight','bold','VerticalAlignment','middle','Clipping','off');
end
writetable(table((1:7)',string(labels(:)),counts(:,1),counts(:,2),counts(:,3),sum(counts,2),'VariableNames',{'Panel','Model','Uniform','Interface','TJ','Total'}),fullfile(out,'Displayed_Counts.csv'));
writetable(table(string({cPath;ePath;iPath;char(pPath)}),'VariableNames',{'SourcePath'}),fullfile(out,'Source_Files.csv'));
writetable(array2table([ii(:),z(:,ii)';jj(:),z(:,jj)'],'VariableNames',{'PoolIndex','x','y','tau'}),fullfile(out,'Adaptive_Bin3_Draw.csv'));
fid=fopen(fullfile(out,'Figure_Notes.txt'),'w'); assert(fid>=0);
fprintf(fid,'Static panels a-c,e-g: reconstructed 410-point spatial draws with rounded training allocations; contours t=0. Panel d: seed 2026, T=5, update 3901, archived bin 3 (t=1--1.5), reference contour t=%.8g; uniform component reconstructed. Not historical batches. NAC-A is restricted to the circular configuration.\n',contourTime); fclose(fid);
base=fullfile(out,'Fig03_Collocation_Strategies'); drawnow; savefig(f,[base '.fig']);
set(f,'PaperPositionMode','auto'); print(f,[base '.png'],'-dpng',sprintf('-r%d',dpi));
exportgraphics(f,[base '.pdf'],'ContentType','vector','BackgroundColor','white');
[im,cm]=imread([base '.png']); if ~isempty(cm), im=im2uint8(ind2rgb(im,cm)); end
imwrite(im,[base '.tiff'],'Compression','lzw','Resolution',dpi);
fprintf('PASS: 7 panels, 410 points each. Adaptive contour t=%.8g\nOutput: %s\n',contourTime,out);
end
