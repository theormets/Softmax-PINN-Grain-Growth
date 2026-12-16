function C03_2_9_Adaptive_Failure
% Plot archived audit results; no training or modification of source files.
work=fileparts(fileparts(mfilename('fullpath')));
R=fullfile(work,'05_Results'); A=fullfile(work,'04_Additional_Experiments');
pInv=fullfile(R,'B10_1_Final_Inventory','20261205_151456_064','Model_Inventory.csv');
pAudit=fullfile(R,'B10_4_Adaptive_Collocation_Audit','20261205_152710_073','Refresh_Metrics.csv');
pRef=fullfile(A,'B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat');
assert(isfile(pInv)&&isfile(pAudit)&&isfile(pRef),'Place script in 03_Verified_Scripts of verified work folder.');
M=portable_readtable(pInv,'TextType','string'); C=portable_readtable(pAudit,'TextType','string');
S=load(pRef,'x','y','times','result'); [~,kk]=min(abs(S.times-3.75));
E=double(S.result.snapshots{kk}); [~,lab]=max(E,[],3);
out=fullfile(work,'06_Figures','C03_2_9_Adaptive_Failure',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
font='Times New Roman'; if ~any(strcmpi(listfonts,font)), font='Liberation Serif'; end
f=figure('Color','w','Units','pixels','Position',[30 30 1700 2000],'Visible','off');
green=[.12 .55 .29]; purple=[.52 .27 .65];
rows=[.72 .40 .08]; cols=[.10 .57];
paths=strings(2,1); allq=table();
for j=1:2
 seed=2025+j; q=sortrows(C(C.Horizon==5 & C.Seed==seed,:),'Epoch'); assert(height(q)==39 && q.Epoch(end)==3901);
 if isempty(allq), allq=q; else, allq=[allq;q]; end
 ax=axes(f,'Position',[cols(j) rows(1) .36 .225]); hold(ax,'on');
 h(1)=plot(ax,q.Epoch,100*q.mean_UniformRefInterfaceFraction,'k--','LineWidth',2.5);
 h(2)=plot(ax,q.Epoch,100*q.mean_DrawInterfaceRefFraction,'Color',green,'LineWidth',2.8);
 h(3)=plot(ax,q.Epoch,100*q.mean_DrawTJRefFraction,'Color',purple,'LineWidth',2.8);
 xlim(ax,[0 4000]); xticks(ax,0:1000:4000); ylim(ax,[0 105]); yticks(ax,0:20:100);
 xlabel(ax,'Refresh epoch'); ylabel(ax,'Reference-interface overlap (%)'); title(ax,sprintf('(%c) Seed %d',char(96+j),seed)); style(ax,font);
 if j==1, lg=legend(ax,h,{'Uniform candidates','Interface draw','TJ draw'},'Orientation','horizontal','Box','off','FontSize',18); lg.Units='normalized'; lg.Position=[.12 .965 .76 .025]; end
 ix=M.Model=="NAC_A" & M.Horizon==5 & M.Seed==seed; assert(nnz(ix)==1);
 paths(j)=fullfile(fileparts(M.FinalPath(ix)),'AdaptivePool_epoch_03901.mat'); B=load(paths(j),'pool','weightsI','weightsTJ');
 z=double(B.pool); assert(isequal(size(z),[3 81920])); wi=double(B.weightsI(:)'); wt=double(B.weightsTJ(:)'); ii=[]; jj=[]; rng(100000+seed+3901,'twister');
 for b=1:10
  ids=(b-1)*8192+(1:8192); ni=163+(b<=9); nt=81+(b<=9);
  [~,a]=mink(-log(max(rand(1,8192),realmin))./max(wi(ids),1e-8),ni);
  key=-log(max(rand(1,8192),realmin))./max(wt(ids),1e-8); key(a)=inf; [~,c]=mink(key,nt);
  ii=[ii ids(a)]; jj=[jj ids(c)]; %#ok<AGROW>
 end
 for k=1:2
  ax=axes(f,'Position',[cols(j) rows(k+1) .36 .245]); hold(ax,'on');
  for phase=1:2, contour(ax,S.x,S.y,double(lab==phase),[.5 .5],'k','LineWidth',1.4); end
  if k==1, ids=ii; color=green; name='Interface draw'; else, ids=jj; color=purple; name='TJ draw'; end
  ids=ids(z(3,ids)>=.7 & z(3,ids)<.8);
  scatter(ax,z(1,ids),z(2,ids),32,color,'filled'); axis(ax,'equal'); xlim(ax,[-1 1]); ylim(ax,[-1 1]); xticks(ax,[-1 0 1]); yticks(ax,[-1 0 1]);
  xlabel(ax,'x'); ylabel(ax,'y'); title(ax,sprintf('(%c) %s',char(96+2*k+j),name)); style(ax,font);
  writetable(array2table(z(:,ids)','VariableNames',{'x','y','tau'}),fullfile(out,sprintf('Seed%d_Draw%d.csv',seed,k)));
 end
end
writetable(allq,fullfile(out,'Refresh_Plot_Data.csv'));
writetable(table([string(pInv);string(pAudit);string(pRef);paths],'VariableNames',{'SourcePath'}),fullfile(out,'Source_Paths.csv'));
base=fullfile(out,'Fig13_Adaptive_Failure'); exportgraphics(f,[base '.pdf'],'ContentType','vector'); exportgraphics(f,[base '.png'],'Resolution',600); exportgraphics(f,[base '.tiff'],'Resolution',600); savefig(f,[base '.fig']);
fid=fopen(fullfile(out,'Figure_Notes.txt'),'w'); fprintf(fid,'Illustrative reconstructed draws, not historical batches. Epoch 3901; physical bin [3.5,4.0); reference snapshot t=%g. Overlap is reference-interface localization, not TJ recall.\n',S.times(kk)); fclose(fid);
close(f); fprintf('Saved to %s\n',out);
end
function style(ax,font)
set(ax,'FontName',font,'FontSize',22,'LineWidth',1.1,'Box','on','TickDir','out'); ax.Title.FontSize=23; ax.Title.FontWeight='bold';
end
