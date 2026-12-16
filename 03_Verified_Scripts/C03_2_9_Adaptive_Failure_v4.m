function C03_2_9_Adaptive_Failure_v4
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
out=fullfile(work,'06_Figures','C03_2_9_Adaptive_Failure_v4',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
font='Times New Roman'; if ~any(strcmpi(listfonts,font)), font='Liberation Serif'; end
f=figure('Color','w','Units','pixels','Position',[30 30 1800 2050],'Visible','off');
green=[.12 .55 .29]; purple=[.52 .27 .65];
rows=[.735 .425 .115]; cols=[.15 .59];
% Shared row labels and column headings; independent of axes layout.
annotation(f,'textbox',[.15 .965 .34 .027],'String','Seed 2026 (successful)','FontName',font,'FontSize',29,'FontWeight','bold','EdgeColor','none','HorizontalAlignment','center');
annotation(f,'textbox',[.59 .965 .34 .027],'String','Seed 2027 (unsuccessful)','FontName',font,'FontSize',29,'FontWeight','bold','EdgeColor','none','HorizontalAlignment','center');
ra=axes(f,'Position',[0 0 1 1],'Visible','off','XLim',[0 1],'YLim',[0 1]);
for k=1:2
 labels={'Interface draw','TJ draw'};
 text(ra,.125,rows(k+1)+.1125,labels{k},'Rotation',90,'HorizontalAlignment','center','VerticalAlignment','middle','FontName',font,'FontSize',29,'FontWeight','bold');
end
paths=strings(2,1); allq=table();
for j=1:2
 seed=2025+j; q=sortrows(C(C.Horizon==5 & C.Seed==seed,:),'Epoch'); assert(height(q)==39 && q.Epoch(end)==3901);
 if isempty(allq), allq=q; else, allq=[allq;q]; end
 ax=axes(f,'Position',[cols(j) rows(1) .34 .195]); hold(ax,'on');
 h(1)=plot(ax,q.Epoch,100*q.mean_UniformRefInterfaceFraction,'k--','LineWidth',3.0);
 h(2)=plot(ax,q.Epoch,100*q.mean_DrawInterfaceRefFraction,'Color',green,'LineWidth',3.2);
 h(3)=plot(ax,q.Epoch,100*q.mean_DrawTJRefFraction,'Color',purple,'LineWidth',3.2);
 xlim(ax,[0 4000]); xticks(ax,0:1000:4000); ylim(ax,[0 105]); yticks(ax,0:20:100);
 xlabel(ax,'Refresh epoch'); if j==1, ylabel(ax,{'Reference-interface','overlap (%)'}); end; title(ax,sprintf('(%c)',char(96+j))); style(ax,font); if j==2, ax.YTickLabel=[]; end
 if j==1
  % Independent legend keys avoid resizing the data axes.
  la=axes(f,'Position',[.12 .018 .82 .027],'Visible','off','XLim',[0 1],'YLim',[0 1]); hold(la,'on');
  xx=[.02 .38 .70]; labels={'Uniform candidates','Interface draw','TJ draw'}; cc={[0 0 0],green,purple}; ls={'--','-','-'};
  for m=1:3
   plot(la,xx(m)+[0 .065],[.5 .5],'Color',cc{m},'LineStyle',ls{m},'LineWidth',3.2);
   text(la,xx(m)+.075,.5,labels{m},'FontName',font,'FontSize',24,'VerticalAlignment','middle','Interpreter','none');
  end
 end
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
  ax=axes(f,'Position',[cols(j) rows(k+1) .34 .225]); hold(ax,'on');
  for phase=1:2, contour(ax,S.x,S.y,double(lab==phase),[.5 .5],'k','LineWidth',1.8); end
  if k==1, ids=ii; color=green; name='Interface draw'; else, ids=jj; color=purple; name='TJ draw'; end
  ids=ids(z(3,ids)>=.7 & z(3,ids)<.8);
  scatter(ax,z(1,ids),z(2,ids),45,color,'filled'); axis(ax,'equal'); xlim(ax,[-1 1]); ylim(ax,[-1 1]); xticks(ax,[-1 0 1]); yticks(ax,[-1 0 1]);
  xlabel(ax,'x'); if j==1, ylabel(ax,'y'); end; title(ax,sprintf('(%c)',char(96+2*k+j))); style(ax,font);
  writetable(array2table(z(:,ids)','VariableNames',{'x','y','tau'}),fullfile(out,sprintf('Seed%d_Draw%d.csv',seed,k)));
 end
end
uistack(ra,'top');
writetable(allq,fullfile(out,'Refresh_Plot_Data.csv'));
writetable(table([string(pInv);string(pAudit);string(pRef);paths],'VariableNames',{'SourcePath'}),fullfile(out,'Source_Paths.csv'));
base=fullfile(out,'Fig13_Adaptive_Failure'); exportgraphics(f,[base '.pdf'],'ContentType','vector'); exportgraphics(f,[base '.png'],'Resolution',600); exportgraphics(f,[base '.tiff'],'Resolution',600); savefig(f,[base '.fig']);
fid=fopen(fullfile(out,'Figure_Notes.txt'),'w'); fprintf(fid,'Illustrative reconstructed draws, not historical batches. Epoch 3901; physical bin [3.5,4.0); reference snapshot t=%g. Overlap is reference-interface localization, not TJ recall.\n',S.times(kk)); fclose(fid);
close(f); fprintf('Saved to %s\n',out);
end
function style(ax,font)
set(ax,'FontName',font,'FontSize',26,'LineWidth',1.1,'Box','on','TickDir','out'); ax.XLabel.FontSize=28; ax.YLabel.FontSize=28; ax.Title.FontSize=29; ax.Title.FontWeight='bold';
end
