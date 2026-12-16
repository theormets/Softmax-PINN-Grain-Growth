function B10_4_Adaptive_Collocation_Audit
% Read-only analysis of saved candidate pools, not historical selected batches.
work=fileparts(fileparts(mfilename('fullpath')));
M=portable_readtable(fullfile(work,'05_Results','B10_1_Final_Inventory','20261205_151456_064','Model_Inventory.csv'),'TextType','string');
M=M(M.Model=="NAC_A",:); assert(height(M)==4 && all(M.InventoryPass));
S=load(fullfile(work,'04_Additional_Experiments','B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat'),'x','y','times','result');
out=fullfile(work,'05_Results','B10_4_Adaptive_Collocation_Audit',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); assert(~isfolder(out)); mkdir(out);
diary(fullfile(out,'B10_4_Report.txt')); cleanup=onCleanup(@() diary('off'));
A=table(); P=table(); epochs=[101 1001 2001 3901]; bins=[3 8]; n=8192; nb=10;
for j=1:height(M)
 T=M.Horizon(j); seed=M.Seed(j); d=fileparts(M.FinalPath(j));
 for e=101:100:3901
  path=fullfile(d,sprintf('AdaptivePool_epoch_%05d.mat',e)); B=load(path,'pool','weightsI','weightsTJ');
  z=double(B.pool); wi=double(B.weightsI(:)'); wt=double(B.weightsTJ(:)');
  assert(isequal(size(z),[3 n*nb]) && numel(wi)==n*nb && numel(wt)==n*nb);
  assert(all(isfinite(z),'all') && all(abs(z(1:2,:))<=1,'all') && all(isfinite(wi)&wi>=0&wi<=1+1e-6) && all(isfinite(wt)&wt>=0&wt<=1+1e-6));
  drawI=[]; drawTJ=[]; rng(100000+seed+e,'twister'); % illustrative, not original training RNG
  for b=1:nb
   ids=(b-1)*n+(1:n); q=z(:,ids); assert(all(q(3,:) >= (b-1)/nb-1e-7 & q(3,:) <= b/nb+1e-7));
   tm=T*(b-.5)/nb; [~,k]=min(abs(S.times(:)-tm)); E=double(S.result.snapshots{k}); Q=sort(E,3,'descend');
   mask=Q(:,:,2)>=.1; % same reference interface definition; bin-midpoint approximation
   inRef=interp2(S.x,S.y,double(mask),q(1,:),q(2,:),'nearest',0)>.5;
   central=hypot(q(1,:),q(2,:))<=.4; % fixed diagnostic region, not training mask
   a=max(wi(ids),1e-8); c=max(wt(ids),1e-8); pa=a/sum(a); pc=c/sum(c);
   ni=floor(1639/nb)+(b<=mod(1639,nb)); nt=floor(819/nb)+(b<=mod(819,nb));
   [~,ii]=mink(-log(max(rand(1,n),realmin))./a,ni); key=-log(max(rand(1,n),realmin))./c; key(ii)=inf; [~,jj]=mink(key,nt);
   drawI=[drawI ids(ii)]; drawTJ=[drawTJ ids(jj)];
   A=[A;table(T,seed,e,b,tm,S.times(k),mean(wi(ids)),mean(wt(ids)),1/sum(pa.^2),1/sum(pc.^2),mean(inRef),sum(pa(inRef)),sum(pc(inRef)),sum(pa(central)),sum(pc(central)),mean(inRef(ii)),mean(inRef(jj)),mean(central(ii)),mean(central(jj)), 'VariableNames',{'Horizon','Seed','Epoch','Bin','BinMidTime','ReferenceTime','MeanInterfaceWeight','MeanTJWeight','InterfaceESS','TJESS','UniformRefInterfaceFraction','InterfaceWeightRefFraction','TJWeightRefFraction','InterfaceWeightCentralFraction','TJWeightCentralFraction','DrawInterfaceRefFraction','DrawTJRefFraction','DrawInterfaceCentralFraction','DrawTJCentralFraction'})];
  end
  P=[P;table(T,seed,e,size(z,2),numel(drawI),numel(drawTJ),numel(intersect(drawI,drawTJ)),true,'VariableNames',{'Horizon','Seed','Epoch','Candidates','IllustrativeInterfaceCount','IllustrativeTJCount','Overlap','PoolPass'})];
  if ismember(e,epochs)
   f=figure('Visible','off','Color','w','Position',[100 100 1100 900]); tl=tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
   for b=bins
    tm=T*(b-.5)/nb; [~,k]=min(abs(S.times(:)-tm)); E=double(S.result.snapshots{k}); [~,lab]=max(E,[],3);
    for kind=1:2
     ax=nexttile(tl); hold(ax,'on'); if kind==1, ix=drawI; label='Interface'; else, ix=drawTJ; label='TJ'; end
     ix=ix(z(3,ix)>=(b-1)/nb & z(3,ix)<b/nb);
     contour(ax,S.x,S.y,double(lab==1),[.5 .5],'k','LineWidth',1.4); contour(ax,S.x,S.y,double(lab==2),[.5 .5],'k','LineWidth',1.4);
     scatter(ax,z(1,ix),z(2,ix),14,'filled'); axis(ax,'equal'); xlim(ax,[-1 1]); ylim(ax,[-1 1]); xlabel(ax,'x'); ylabel(ax,'y'); title(ax,sprintf('%s draw | t bin %.2f-%.2f',label,T*(b-1)/nb,T*b/nb));
    end
   end
   title(tl,sprintf('T=%d, seed=%d, refresh %d | illustrative draws; FDM contours at bin midpoint',T,seed,e));
   exportgraphics(f,fullfile(out,sprintf('T%d_seed%d_epoch%d.png',T,seed,e)),'Resolution',180); close(f);
  end
 end
 fprintf('T=%d seed=%d | 39 pools audited\n',T,seed);
end
assert(height(P)==156 && height(A)==1560 && all(P.PoolPass) && all(P.Overlap==0));
writetable(P,fullfile(out,'Pool_Audit.csv')); writetable(A,fullfile(out,'Bin_Metrics.csv'));
vars={'MeanInterfaceWeight','MeanTJWeight','InterfaceESS','TJESS','UniformRefInterfaceFraction','InterfaceWeightRefFraction','TJWeightRefFraction','InterfaceWeightCentralFraction','TJWeightCentralFraction','DrawInterfaceRefFraction','DrawTJRefFraction','DrawInterfaceCentralFraction','DrawTJCentralFraction'};
G=groupsummary(A,{'Horizon','Seed','Epoch'},'mean',vars); writetable(G,fullfile(out,'Refresh_Metrics.csv'));
f=figure('Visible','off','Color','w','Position',[100 100 1200 800]); tl=tiledlayout(f,2,2,'TileSpacing','compact');
for j=1:height(M)
 ax=nexttile(tl); g=G(G.Horizon==M.Horizon(j)&G.Seed==M.Seed(j),:); hold(ax,'on');
 plot(ax,g.Epoch,g.mean_UniformRefInterfaceFraction,'k--','LineWidth',1.3); plot(ax,g.Epoch,g.mean_DrawInterfaceRefFraction,'LineWidth',1.5); plot(ax,g.Epoch,g.mean_DrawTJRefFraction,'LineWidth',1.5); ylim(ax,[0 1]); grid(ax,'on'); xlabel(ax,'Refresh epoch'); ylabel(ax,'Reference interface fraction'); title(ax,sprintf('T=%d, seed=%d',M.Horizon(j),M.Seed(j))); legend(ax,{'Uniform candidates','Illustrative interface draw','Illustrative TJ draw'},'Location','best');
end
exportgraphics(f,fullfile(out,'Reference_Interface_Coverage.png'),'Resolution',180); close(f);
fprintf('B10.4 complete | pools %d/156 | bins %d/1560\n',height(P),height(A)); disp(G(ismember(G.Epoch,[101 3901]),{'Horizon','Seed','Epoch','mean_InterfaceESS','mean_TJESS','mean_DrawInterfaceRefFraction','mean_DrawTJRefFraction','mean_DrawInterfaceCentralFraction','mean_DrawTJCentralFraction'})); fprintf('Output: %s\n',out);
end
