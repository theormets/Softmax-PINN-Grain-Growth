function C01_Master_Publication_Figures_v3_1
% Frozen verified study; plotting only. Edit selectedFigures and styling here.
selectedFigures=[1 3:14];
work=fileparts(fileparts(mfilename('fullpath')));
font='Times New Roman'; if ~any(strcmpi(listfonts,font)), font='Liberation Serif'; end
fs=20; lw=2.7; dpi=600; visible='off';
models=["FDM","NAC_U","NAC_I","NAC_ITJ","NAC_A","NAC_Soft_U","NAC_Soft_I","Stationary"];
colors=[0 0 0;.12 .39 .70;.12 .55 .29;.52 .27 .65;.90 .43 .08;.28 .65 .83;.76 .16 .19;.50 .50 .50];
styles={'-','--','-','-.','--',':',':','--'};
phaseColors=[232 182 107;144 184 211;168 205 166]/255;
root=fullfile(work,'06_Figures','C01_Master_Publication_v3_1',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(root);
R=fullfile(work,'05_Results'); A=fullfile(work,'04_Additional_Experiments');
pInv=fullfile(R,'B10_1_Final_Inventory','20261205_151456_064');
pEval=fullfile(R,'B10_2_Independent_Reevaluation','20261205_151841_557');
pTab=fullfile(R,'B10_3_Consolidated_Tables','20261205_152307_039');
pAdapt=fullfile(R,'B10_4_Adaptive_Collocation_Audit','20261205_152710_073');
pPhys=fullfile(R,'B10_5_Final_Physical_Validation','20261205_153353_104');
pConv=fullfile(A,'B07_5_Thin_Interface_Convergence','20261204_095450_635');
pCk=fullfile(R,'B08_2c_Checkpoint_Audit','20261204_164305_594');
pRef=fullfile(A,'B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat');
names={'Physical_Configuration','','Collocation_Strategies','FDM_Convergence','Microstructure_Evolution','Prediction_Errors','Physical_Evolution','Triple_Junction','MultiSeed','Softmax_Ablation','Long_Horizon','Adaptive_Failure','TJ_Radius_Sensitivity','Training_Convergence'};
assert(all(ismember(selectedFigures,[1 3:14]))); selectedFigures=unique(selectedFigures,'stable');
status=table(); sources=strings(0,1); d=''; f=[]; S=[]; M=[];
diary(fullfile(root,'Figure_Generation_Report.txt')); cleanup=onCleanup(@()diary('off'));
for id=selectedFigures(:)'
  d=fullfile(root,sprintf('Fig%02d_%s',id,names{id})); mkdir(d); sources=strings(0,1); f=[];
  try
    switch id
      case 1, fig01();
      case 3, fig03();
      case 4, fig04();
      case 5, fig05();
      case 6, fig06();
      case 7, fig07();
      case 8, fig08();
      case 9, fig09();
      case 10, fig10();
      case 11, fig11();
      case 12, fig12();
      case 13, fig13();
      case 14, fig14();
    end
    assert(isgraphics(f,'figure')); if ~isfile(fullfile(d,'Figure_Notes.txt')), notes('Verified numerical source files are listed in Source_Files.csv. No new training or simulation.'); end; commonlegend(); drawnow; set(findall(f,'Type','legend'),'Visible','on'); drawnow;
    base=fullfile(d,sprintf('Fig%02d_%s',id,names{id}));
    savefig(f,[base '.fig']);
    set(f,'PaperPositionMode','auto'); print(f,[base '.png'],'-dpng',sprintf('-r%d',dpi),'-opengl');
    % Raster PDF for field maps, vector PDF for quantitative line plots.
    if ismember(id,[1 3 5 11 12]), ct='image'; else, ct='vector'; end
    if strcmp(ct,'image'), exportgraphics(f,[base '.pdf'],'ContentType','image','Resolution',dpi,'BackgroundColor','white'); else, exportgraphics(f,[base '.pdf'],'ContentType','vector','BackgroundColor','white'); end
    [im,cm]=imread([base '.png']); if ~isempty(cm), im=im2uint8(ind2rgb(im,cm)); end
    imwrite(im,[base '.tiff'],'Compression','lzw','Resolution',dpi);
    ok=true; msg="";
  catch ME
    ok=false; msg=string(getReport(ME,'extended','hyperlinks','off')); fprintf(2,'%s\n',msg);
  end
  if isgraphics(f,'figure'), close(f); end
  writetable(table(unique(sources,'stable'),'VariableNames',{'SourcePath'}),fullfile(d,'Source_Files.csv'));
  status=[status;table(id,string(names{id}),ok,msg,'VariableNames',{'Figure','Name','Pass','Note'})];
  fprintf('Fig%02d | PASS=%d | %s\n',id,ok,d); writetable(status,fullfile(root,'Figure_Status.csv'));
end
fprintf('Completed %d/%d figures. Output: %s\n',sum(status.Pass),height(status),root);
% Helpers ---------------------------------------------------------------
function logsrc(p), assert(isfile(p),'Missing source: %s',p); sources(end+1,1)=string(p); end
function T=csv(p,copyName)
 logsrc(p); T=portable_readtable(p,'TextType','string'); if nargin>1, writetable(T,fullfile(d,copyName)); end
end
function ref()
 logsrc(pRef); if isempty(S), S=load(pRef,'p','x','y','times','result'); end
 assert(S.p.L==5 && abs(S.p.kappa-.0004)<1e-12 && S.p.alpha_t==1);
end
function E=field(tag,T,seed,t)
 ref(); if tag=="FDM", [v,k]=min(abs(S.times-t)); assert(v<1e-8); E=double(S.result.snapshots{k}); return; end
 path=finalpath(tag,T,seed); logsrc(path); B=load(path,'snaps','times','x','y'); assert(isequal(B.x,S.x)&&isequal(B.y,S.y)); k=find(abs(B.times-t)<1e-8); assert(isscalar(k)); E=double(B.snaps{k}); assert(all(isfinite(E),'all'));
end
function path=finalpath(tag,T,seed)
 p=fullfile(pInv,'Model_Inventory.csv'); logsrc(p); if isempty(M), M=portable_readtable(p,'TextType','string'); assert(height(M)==19 && all(M.InventoryPass)); end
 q=M.Model==tag & M.Horizon==T & M.Seed==seed; assert(nnz(q)==1); path=M.FinalPath(q);
end
function newfig(w,h), f=figure('Visible',visible,'Color','w','Units','pixels','Position',[30 30 w h],'InvertHardcopy','off'); end
function tl=gridlayout(nr,nc)
 % Explicit axes positions, independent of tiledlayout/legend reflow.
 tl=[nr nc];
end
function ax=panel(tl,k)
 nr=tl(1); nc=tl(2); r=floor((k-1)/nc); c=mod(k-1,nc);
 left=.085; right=.025; top=.075; bottom=.14; gx=.080; gy=.105;
 if id==5, left=.075; right=.018; top=.045; bottom=.065; gx=.018; gy=.017; end
 if id==3, left=.065; right=.025; gx=.048; bottom=.19; end
 if id==12, gy=.085; bottom=.11; end
 if id==9 || id==10, bottom=.085; end
 if nr==1, top=.105; bottom=.23; end
 ww=(1-left-right-(nc-1)*gx)/nc; hh=(1-top-bottom-(nr-1)*gy)/nr;
 pos=[left+c*(ww+gx),1-top-hh-r*(hh+gy),ww,hh];
 if id==12 && k>2
  fp=get(f,'Position'); sw=hh*fp(4)/fp(3); pos(1)=.5+(2*c-1)*(.045+sw/2)-sw/2; pos(3)=sw;
 end
 ax=axes(f,'Position',pos); setup(ax);
end
function setup(ax), hold(ax,'on'); set(ax,'FontName',font,'FontSize',fs,'FontWeight','bold','LineWidth',1.4,'TickDir','out','Box','on','Layer','top'); end
function label(ax,k), text(ax,-.015,1.075,sprintf('(%c)',char(96+k)),'Units','normalized','FontName',font,'FontSize',fs+2,'FontWeight','bold','Clipping','off','VerticalAlignment','bottom'); end
function axeslabels(ax,x,y), xlabel(ax,x,'FontSize',fs+2,'FontWeight','bold'); ylabel(ax,y,'FontSize',fs+2,'FontWeight','bold'); end
function lg=leg(ax,varargin)
 % Native automatic legends intentionally suppressed; explicit legend strips below.
 lg=[];
end
function strip(x0,x1,y,labels,cc,ss,markers)
 % Real line/text objects in a dedicated axes: included in FIG, PNG, PDF.
 n=numel(labels); a=axes(f,'Position',[x0 y x1-x0 .052],'Visible','off','XLim',[0 n],'YLim',[0 1]); hold(a,'on');
 for u=1:n
  xx=u-1; plot(a,xx+[.035 .24],[.5 .5],'Color',cc(u,:),'LineStyle',ss{u},'LineWidth',lw,'Marker',markers{u},'MarkerIndices',2,'MarkerSize',6,'Clipping','off');
  text(a,xx+.28,.5,labels{u},'FontName',font,'FontSize',fs-5,'FontWeight','bold','Interpreter','none','VerticalAlignment','middle','Clipping','off');
 end
end
function commonlegend()
 switch id
  case 3
   strip(.26,.78,.035,{'Uniform','Interface','TJ'},colors(2:4,:),{'none','none','none'},{'o','o','o'});
  case 4
   strip(.075,.34,.035,{'101 vs 201','201 vs 401'},colors(2:3,:),{'-','-'},{'o','o'});
   strip(.38,.68,.035,{'2e-4 vs 1e-4','1e-4 vs 5e-5'},colors(2:3,:),{'-','-'},{'o','o'});
   strip(.72,.97,.035,{'Spatial','Temporal'},colors([2 5],:),{'-','-'},{'o','s'});
  case {6,7,8,11,13,14}
   switch id
    case 6, ix=[2:5 8];
    case {7,8,13}, ix=1:5;
    case 11, ix=2:3;
    case 14, ix=2:5;
   end
   labs=cellstr(short(models(ix))); mk=repmat({'none'},1,numel(ix));
   if id==11, strip(.32,.70,.025,labs,colors(ix,:),styles(ix),mk); else, strip(.13,.91,.025,labs,colors(ix,:),styles(ix),mk); end
  case 12
   strip(.12,.92,.018,{'Uniform candidates','Interface draw','TJ draw'},colors([1 3 4],:),{'--','-','-'},{'none','none','none'});
 end
end
function s=short(tag), s=replace(tag,"NAC_","NAC-"); s=replace(s,"_","-"); end
function h=lineplot(ax,x,y,tag,varargin)
 k=find(models==tag); assert(isscalar(k)); h=plot(ax,x,y,'Color',colors(k,:),'LineStyle',styles{k},'LineWidth',lw,'DisplayName',short(tag),varargin{:});
end
function T=select(T,tag,H,seed), T=T(T.Model==tag & T.Horizon==H & T.Seed==seed,:); assert(~isempty(T),'Missing model rows'); if ismember('Time',T.Properties.VariableNames), T=sortrows(T,'Time'); end; end
function map(ax,E), [~,lab]=max(E,[],3); imagesc(ax,S.x,S.y,lab); colormap(ax,phaseColors); clim(ax,[.5 3.5]); axis(ax,'xy'); axis(ax,'image'); xlim(ax,[-1 1]); ylim(ax,[-1 1]); xticks(ax,[-1 0 1]); yticks(ax,[-1 0 1]); end
function borders(ax,E), [~,lab]=max(E,[],3); for q=1:2, contour(ax,S.x,S.y,double(lab==q),[.5 .5],'k','LineWidth',1.3,'HandleVisibility','off'); end; end
function arr(ax,a,b,h), v=b-a; u=v/norm(v); n=[-u(2) u(1)]; c=b-h*u; plot(ax,[a(1) b(1)],[a(2) b(2)],'k-','LineWidth',1.6); plot(ax,[c(1)+.45*h*n(1) b(1) c(1)-.45*h*n(1)],[c(2)+.45*h*n(2) b(2) c(2)-.45*h*n(2)],'k-','LineWidth',1.6); end
function fig01()
 ref(); E=field("FDM",20,0,0); p=S.p; [~,lab]=max(E,[],3); assert(abs(nnz(lab==1)*p.dx*p.dy-.2835)<1e-10); newfig(2100,720);
 pos=[120 135 490 490;775 135 490 490;1510 135 490 490]./[2100 720 2100 720]; ax=gobjects(1,3); for k=1:3, ax(k)=axes(f,'Position',pos(k,:)); setup(ax(k)); end
 map(ax(1),E); r=p.radius0; j=r+p.delta*atanh(1/3);
 text(ax(1),0,.12,'\eta_1','FontSize',25,'FontWeight','bold','HorizontalAlignment','center'); text(ax(1),-.64,.73,'\eta_2','FontSize',25,'FontWeight','bold'); text(ax(1),.64,.73,'\eta_3','FontSize',25,'FontWeight','bold','HorizontalAlignment','center');
 plot(ax(1),[0 0],[-j j],'ko','MarkerFaceColor','k','LineStyle','none'); for signj=[-1 1], arr(ax(1),[.55 signj*.40],[0 signj*j],.045); text(ax(1),.60,signj*.40,'TJ','FontSize',fs,'FontWeight','bold'); end
 arr(ax(1),[0 0],[r 0],.035); arr(ax(1),[r 0],[0 0],.035); text(ax(1),r/2,-.13,'R_0','FontSize',fs+2,'FontWeight','bold','HorizontalAlignment','center');
 imagesc(ax(2),S.x,S.y,E(:,:,1)); colormap(ax(2),parula(256)); clim(ax(2),[0 1]); axis(ax(2),'xy'); axis(ax(2),'image'); xlim(ax(2),[-1 1]); ylim(ax(2),[-1 1]); xticks(ax(2),[-1 0 1]); yticks(ax(2),[-1 0 1]); contour(ax(2),S.x,S.y,E(:,:,1),[.1 .1],'w--'); contour(ax(2),S.x,S.y,E(:,:,1),[.9 .9],'w-');
 c=axes(f,'Position',[1295 175 24 410]./[2100 720 2100 720]); cv=linspace(0,1,256)'; imagesc(c,[0 1],cv,repmat(cv,1,2)); colormap(c,parula(256)); clim(c,[0 1]); setup(c); set(c,'YDir','normal','XTick',[],'YTick',[0 .5 1],'YAxisLocation','right','XLim',[0 1],'YLim',[0 1]); text(c,.5,1.09,'\eta_1','Units','normalized','FontSize',fs+2,'FontWeight','bold','HorizontalAlignment','center','Clipping','off');
 [~,iy]=min(abs(S.y)); lc=[.71 .42 .09;.15 .42 .61;.21 .49 .24]; for k=1:3, plot(ax(3),S.x,E(iy,:,k),'Color',lc(k,:),'LineWidth',lw,'DisplayName',sprintf('\\eta_%d',k)); end
 xline(ax(3),-r,':','HandleVisibility','off'); xline(ax(3),r,':','HandleVisibility','off'); xlim(ax(3),[-1 1]); ylim(ax(3),[-.025 1.05]); pbaspect(ax(3),[1 1 1]); lg=legend(ax(3),'Location','southoutside','Orientation','horizontal','Box','off','FontSize',fs-2); lg.Units='normalized'; lg.Position=[1510 16 490 50]./[2100 720 2100 720];
 for k=1:3, ax(k).Position=pos(k,:); label(ax(k),k); if k<3, axeslabels(ax(k),'x','y'); else, axeslabels(ax(k),'x at y = 0','Order parameter'); end; end
 writetable(table(S.x(:),reshape(E(iy,:,1),[],1),reshape(E(iy,:,2),[],1),reshape(E(iy,:,3),[],1),'VariableNames',{'x','Eta1','Eta2','Eta3'}),fullfile(d,'Initial_Profile.csv'));
end
function [z,ii,jj]=drawpool(seed,e)
 path=fullfile(fileparts(finalpath("NAC_A",5,seed)),sprintf('AdaptivePool_epoch_%05d.mat',e)); logsrc(path); B=load(path,'pool','weightsI','weightsTJ'); z=double(B.pool); assert(isequal(size(z),[3 81920])); wi=double(B.weightsI(:)'); wt=double(B.weightsTJ(:)'); ii=[]; jj=[]; rng(100000+seed+e,'twister');
 for b=1:10, ids=(b-1)*8192+(1:8192); ni=163+(b<=9); nt=81+(b<=9); [~,a]=mink(-log(max(rand(1,8192),realmin))./max(wi(ids),1e-8),ni); key=-log(max(rand(1,8192),realmin))./max(wt(ids),1e-8); key(a)=inf; [~,c]=mink(key,nt); ii=[ii ids(a)]; jj=[jj ids(c)]; end
end
function fig03()
 ref(); rng(2026,'twister'); newfig(2000,650); tl=gridlayout(1,4); E=field("FDM",20,0,0); r=S.p.radius0; w=2*S.p.delta; j=r+S.p.delta*atanh(1/3); U=2*rand(2,4096)-1; a=2*pi*rand(1,2048); rad=r+w*(2*rand(1,2048)-1); C=[rad.*cos(a);rad.*sin(a)]; V=[w*(2*rand(1,410)-1);(r+(1-r)*rand(1,410)).*(2*(rand(1,410)>.5)-1)]; a=2*pi*rand(1,819); rad=.08*sqrt(rand(1,819)); J=[rad.*cos(a);rad.*sin(a)+j*(2*(rand(1,819)>.5)-1)]; [z,ii,jj]=drawpool(2026,3901); b=3; ii=ii(z(3,ii)>=(b-1)/10 & z(3,ii)<b/10); jj=jj(z(3,jj)>=(b-1)/10 & z(3,jj)<b/10); [~,k]=min(abs(S.times-1.25)); D={U(:,1:410),[],[];U(:,1:164),[C(:,1:205) V(:,1:41)],[];U(:,1:164),[C(:,1:123) V(:,1:41)],J(:,1:82);2*rand(2,164)-1,z(1:2,ii),z(1:2,jj)};
 for k2=1:4, ax=panel(tl,k2); if k2==4, borders(ax,double(S.result.snapshots{k})); else, borders(ax,E); end; for g=1:3, q=D{k2,g}; if ~isempty(q), groupNames={'Uniform','Interface','TJ'}; scatter(ax,q(1,:),q(2,:),11,colors(g+1,:),'filled','MarkerFaceAlpha',.82,'DisplayName',groupNames{g}); writetable(array2table(q','VariableNames',{'x','y'}),fullfile(d,sprintf('Panel%d_Group%d.csv',k2,g))); end; end; axis(ax,'equal'); xlim(ax,[-1 1]); ylim(ax,[-1 1]); axeslabels(ax,'x','y'); label(ax,k2); text(ax,.5,1.065,short(models(k2+1)),'Units','normalized','HorizontalAlignment','center','FontWeight','bold','FontSize',fs-2,'Clipping','off');  end
 notes('Panels a-c: illustrative 410-point static spatial draws using rounded implemented fractions; static geometry at t=0. Panel d: illustrative adaptive bin 3, epoch 3901, seed 2026, T=5; uniform 164 points illustrative; FDM contour nearest bin midpoint. Not historical batches. Green=interface, purple=TJ, blue=uniform.');
end
function fig04()
 C=csv(fullfile(pConv,'B07_5_Convergence.csv'),'Convergence.csv'); O=csv(fullfile(pConv,'B07_5_ObservedOrders.csv'),'ObservedOrders.csv'); newfig(1800,650); tl=gridlayout(1,3); sets={ ["space_101_vs_201_common101","space_201_vs_401_common101"],["time_2e-4_vs_1e-4","time_1e-4_vs_5e-5"]}; labs={{'101 vs 201','201 vs 401'},{'2e-4 vs 1e-4','1e-4 vs 5e-5'}};
 for k=1:2, ax=panel(tl,k); for j=1:2, v=sets{k}; q=C(C.Comparison==v(j)&C.Time>0,:); assert(~isempty(q)); semilogy(ax,q.Time,q.RMSE*10^(3+4*(k==2)),'-o','LineWidth',lw,'Color',colors(j+1,:),'DisplayName',labs{k}{j}); end; ax.YScale='linear'; if k==2, axeslabels(ax,'Time','Self-convergence RMSE (\times10^{-7})'); else, axeslabels(ax,'Time','Self-convergence RMSE (\times10^{-3})'); end; leg(ax); label(ax,k); end
 ax=panel(tl,3); plot(ax,O.Time,O.SpatialOrderCommon101,'-o','LineWidth',lw,'DisplayName','Spatial','Color',colors(2,:)); plot(ax,O.Time,O.TemporalOrder,'-s','LineWidth',lw,'DisplayName','Temporal','Color',colors(5,:)); yline(ax,2,':','HandleVisibility','off'); yline(ax,1,':','HandleVisibility','off'); axeslabels(ax,'Time','Observed order'); leg(ax); label(ax,3);
end
function fig05()
 ref(); tags=models(1:5); ts=[0 1 3 5]; newfig(1500,1770); tl=gridlayout(5,4);
 for i=1:5, for j=1:4, ax=panel(tl,(i-1)*4+j); E=field(tags(i),5,2026,ts(j)); map(ax,E); borders(ax,E); if i==1, text(ax,.5,1.08,sprintf('t = %g',ts(j)),'Units','normalized','HorizontalAlignment','center','FontWeight','bold','FontSize',fs,'Clipping','off'); end; if j==1, ylabel(ax,short(tags(i)),'Interpreter','none','FontSize',fs,'FontWeight','bold'); else, ax.YTickLabel=[]; end; if i<5, ax.XTickLabel=[]; else, xlabel(ax,'x'); end; end; end
 notes('Dominant phase maps, seed 2026. Orange=phase 1, blue=phase 2, green=phase 3. Row and time identifiers are essential data labels, not titles.');
end
function fig06()
 yl={'Field RMSE','Interface RMSE'}; C=csv(fullfile(pEval,'All_TimeMetrics.csv'),'All_TimeMetrics.csv'); newfig(1750,700); tl=gridlayout(1,2); for k=1:2, ax=panel(tl,k); for tag=models(2:5), q=select(C,tag,5,2026); if k==1, y=q.RMSE; else, y=q.InterfaceRMSE; end; lineplot(ax,q.Time,y,tag,'Marker','o'); end; if k==1, lineplot(ax,q.Time,q.StationaryRMSE,"Stationary"); end; axeslabels(ax,'Time',yl{k}); leg(ax); label(ax,k); end
end
function fig07()
 C=csv(fullfile(pPhys,'Physical_TimeSeries.csv'),'Physical_TimeSeries.csv'); cols={'Area','R2','Energy'}; yl={'Grain area','R_{eq}^2','\Delta F (\times10^{-3})'}; newfig(1900,680); tl=gridlayout(1,3); for k=1:3, ax=panel(tl,k); for tag=models(1:5), if tag=="FDM", q=select(C,tag,20,0); q=q(q.Time<=5,:); else, q=select(C,tag,5,2026); end; y=q.(cols{k}); if k==3, y=1000*(y-y(1)); end; lineplot(ax,q.Time,y,tag,'Marker','o'); end; axeslabels(ax,'Time',yl{k}); xlim(ax,[0 5]); xticks(ax,0:5); leg(ax); label(ax,k); end
end
function fig08()
 C=csv(fullfile(pPhys,'TJ_RadiusSensitivity.csv'),'TJ_RadiusSensitivity.csv'); C=C(abs(C.Radius-.06)<1e-10,:); newfig(1750,1250); tl=gridlayout(2,2); cols={'AngleMAE','PositionError','TJy','TJy'}; yl={'TJ angle MAE (deg)','TJ position error','Upper TJ y-coordinate','Lower TJ y-coordinate'};
 for k=1:4
  ax=panel(tl,k);
  for tag=models(1:5)
   if tag=="FDM", q=select(C,tag,20,0); q=q(q.Time<=5,:); else, q=select(C,tag,5,2026); end
   if k<=2
    if tag=="FDM", continue; end
    t=unique(q.Time); y=nan(size(t)); for j=1:numel(t), r=q(q.Time==t(j)&q.Valid,:); if height(r)==2, y(j)=mean(r.(cols{k})); end; end
   else
    side=1; if k==4, side=-1; end; q=q(q.Side==side,:); t=q.Time; y=q.(cols{k}); y(~q.Valid)=NaN;
   end
   lineplot(ax,t,y,tag,'Marker','o');
  end
  axeslabels(ax,'Time',yl{k}); leg(ax); label(ax,k);
 end
 notes('Radius 0.06. Errors averaged over both junctions only when both are valid. Position panels show signed vertical junction coordinate.');
end
function fig09()
 C=csv(fullfile(pTab,'T5_IndividualSeeds.csv'),'IndividualSeeds.csv'); tags=models(2:5); newfig(1850,1250); tl=gridlayout(2,2); cols={'FinalRMSE','FinalAreaRelativeErrorPct','MeanTJAngleMAE','MeanTJPositionError'}; yl={'Final field RMSE','Final area error (%)','Mean TJ angle MAE (deg)','Mean TJ position error'};
 for k=1:4
  ax=panel(tl,k);
  for j=1:4
   q=C(C.Model==tags(j),:); assert(height(q)==3); y=q.(cols{k}); valid=true(size(y)); if k>=3, valid=q.ValidTJCount==q.ExpectedTJCount; end
   c=colors(j+1,:); if k<3, plot(ax,j,mean(y(valid)),'d','Color',c,'MarkerFaceColor',c,'MarkerSize',10,'HandleVisibility','off'); else, errorbar(ax,j,mean(y(valid)),std(y(valid)), 'd','Color',c,'MarkerFaceColor',c,'LineWidth',2.1,'CapSize',12,'HandleVisibility','off'); end
   for s=1:height(q), xx=j+.11*(q.Seed(s)-2027); if valid(s), plot(ax,xx,y(s),'o','Color',c,'MarkerFaceColor','w','MarkerSize',8,'LineWidth',1.7); else, plot(ax,xx,y(s),'x','Color',c,'MarkerSize',13,'LineWidth',2.5); end; end
  end
  xlim(ax,[.5 4.5]); xticks(ax,1:4); xticklabels(ax,short(tags)); axeslabels(ax,'Sampling strategy',yl{k}); label(ax,k); ylim(ax,[0 max(ylim(ax))*1.12]); h1=plot(ax,NaN,NaN,'ko','MarkerFaceColor','w'); h2=plot(ax,NaN,NaN,'kd','MarkerFaceColor','k'); if k>=3, h3=plot(ax,NaN,NaN,'kx','LineWidth',2); lg=legend(ax,[h1 h2 h3],{'Seed','Mean +/- SD','Incomplete TJ'},'Location','northwest','FontSize',fs-5,'Box','off'); else, lg=legend(ax,[h1 h2],{'Seed','Mean'},'Location','northwest','FontSize',fs-5,'Box','off'); end
 end
 notes('Open circles: individual seeds, filled diamonds: mean (global panels); mean +/- sample SD (TJ panels). Cross: incomplete TJ detection, excluded from TJ complete-case mean/SD only. All global metrics retain failed seed. NAC-A TJ statistics here use 2 complete seeds, unlike available-case table.');
end
function fig10()
 C=csv(fullfile(pTab,'Softmax_Ablation.csv'),'Softmax_Ablation.csv'); tags=["NAC_U","NAC_Soft_U","NAC_I","NAC_Soft_I"]; cols={'PartitionMax','FinalRMSE','FinalInterfaceRMSE','FinalAreaRelativeErrorPct'}; yl={'Maximum partition error','Final field RMSE','Final interface RMSE','Final area error (%)'}; newfig(1750,1200); tl=gridlayout(2,2);
 for k=1:4, ax=panel(tl,k); yy=zeros(1,4); for j=1:4, q=C(C.Model==tags(j),:); assert(height(q)==1); yy(j)=q.(cols{k}); end; h=bar(ax,1:4,yy,.65,'FaceColor','flat'); h.CData=colors([2 6 3 7],:); if k==1, ax.YScale='log'; ylim(ax,[1e-8 1e-1]); end; xticks(ax,1:4); xticklabels(ax,{'Hard-U','Soft-U','Hard-I','Soft-I'}); axeslabels(ax,'Constraint strategy',yl{k}); label(ax,k); end
 notes('Single seed 2026, T=5; soft penalty weight 100. No output renormalization.');
end
function fig11()
 C=csv(fullfile(pTab,'Horizon_Comparison.csv'),'Horizon_Comparison.csv'); P=csv(fullfile(pPhys,'Physical_Summary.csv'),'Physical_Summary.csv'); newfig(1850,1250); tl=gridlayout(2,3); cols={'FinalRMSE','FinalAreaRelativeErrorPct','FinalSymmetryYRMSE'}; yl={'Final field RMSE','Final area error (%)','Reflection symmetry RMSE'};
 for k=1:3, ax=panel(tl,k); for tag=models(2:3), if k==3, q=P(P.Model==tag & P.Seed==2026,:); else, q=C(C.Model==tag & C.Seed==2026,:); end; q=sortrows(q,'Horizon'); assert(height(q)==3); lineplot(ax,q.Horizon,q.(cols{k}),tag,'Marker','o'); end; xticks(ax,[5 10 20]); axeslabels(ax,'Training horizon',yl{k}); leg(ax); label(ax,k); end
 for j=1:3, ax=panel(tl,3+j); tag=models(j); E=field(tag,20,2026,20); map(ax,E); axeslabels(ax,'x','y'); label(ax,3+j); text(ax,.5,1.065,short(tag)+' (t=20)','Units','normalized','Interpreter','none','HorizontalAlignment','center','FontWeight','bold','FontSize',fs,'Clipping','off'); end
 notes('Panels d-f: FDM, NAC-U, NAC-I at t=20. Independent T=20 training; not extrapolation.');
end
function fig12()
 C=csv(fullfile(pAdapt,'Refresh_Metrics.csv'),'Refresh_Metrics.csv'); newfig(1700,1800); tl=gridlayout(3,2); ref(); [~,kk]=min(abs(S.times-3.75)); E=double(S.result.snapshots{kk});
 for j=1:2
  seed=2025+j; ax=panel(tl,j); q=C(C.Horizon==5 & C.Seed==seed,:); q=sortrows(q,'Epoch'); assert(height(q)==39); plot(ax,q.Epoch,q.mean_UniformRefInterfaceFraction,'k--','LineWidth',lw,'DisplayName','Uniform candidates'); plot(ax,q.Epoch,q.mean_DrawInterfaceRefFraction,'Color',colors(3,:),'LineWidth',lw,'DisplayName','Interface draw'); plot(ax,q.Epoch,q.mean_DrawTJRefFraction,'Color',colors(4,:),'LineWidth',lw,'DisplayName','TJ draw'); ylim(ax,[0 1]); axeslabels(ax,'Refresh epoch','Reference interface fraction'); leg(ax); label(ax,j); text(ax,.5,1.065,sprintf('Seed %d',seed),'Units','normalized','HorizontalAlignment','center','FontWeight','bold','FontSize',fs-2,'Clipping','off');
  [z,ii,jj]=drawpool(seed,3901); for k=1:2, ax=panel(tl,2*k+j); borders(ax,E); if k==1, ix=ii; else, ix=jj; end; ix=ix(z(3,ix)>=.7 & z(3,ix)<.8); scatter(ax,z(1,ix),z(2,ix),22,colors(k+2,:),'filled'); axis(ax,'equal'); xlim(ax,[-1 1]); ylim(ax,[-1 1]); axeslabels(ax,'x','y'); label(ax,2*k+j); kinds={'Interface draw','TJ draw'}; text(ax,.5,1.065,kinds{k},'Units','normalized','HorizontalAlignment','center','FontWeight','bold','FontSize',fs-3,'Clipping','off'); writetable(array2table(z(:,ix)','VariableNames',{'x','y','tau'}),fullfile(d,sprintf('Seed%d_Draw%d.csv',seed,k))); end
 end
 notes('Left seed 2026; right seed 2027. Middle interface draw; bottom TJ draw. Epoch 3901, t bin 3.5-4.0, nearest FDM bin midpoint. Illustrative draws, not historical batches. Alignment is interface fraction, not TJ-core recall.');
end
function fig13()
 C=csv(fullfile(pPhys,'TJ_RadiusSummary.csv'),'TJ_RadiusSummary.csv');
 newfig(1850,1150);
 tl=gridlayout(2,2);
 cols={'MeanAngleMAE','MeanPositionError','MeanDeviation120','ValidCount'};
 yl={'Mean TJ angle MAE (deg)','Mean TJ position error','Deviation from 120 deg','Valid junction count (of 30)'};
 for k=1:4
  ax=panel(tl,k);
  for tag=models(2:5)
   q=C(C.Model==tag & C.Horizon==5,:);
   rr=unique(q.Radius);
   yy=nan(size(rr));
   ss=yy;
   for j=1:numel(rr)
    z=q(q.Radius==rr(j),:);
    if k==4
     v=z.ValidCount;
    else
     z=z(z.ValidCount==z.ExpectedCount,:);
     v=z.(cols{k});
    end
    if ~isempty(v)
     if k==4
      yy(j)=sum(v);
      ss(j)=0;
     else
      yy(j)=mean(v);
      ss(j)=std(v);
     end
    end
   end
   i=find(models==tag);
   errorbar(ax,rr,yy,ss,'Color',colors(i,:),'LineStyle',styles{i}, ...
    'Marker','o','LineWidth',lw,'DisplayName',short(tag));
  end
  if k==3
   F=csv(fullfile(pPhys,'TJ_RadiusSensitivity.csv'));
   F=F(F.Model=="FDM" & F.Time>0 & F.Time<=5 & F.Valid,:);
   rr=unique(F.Radius);
   yy=arrayfun(@(r)mean(F.Deviation120(F.Radius==r)),rr);
   lineplot(ax,rr,yy,"FDM",'Marker','o');
  end
  if k==4
   ylim(ax,[0 35]);
   counts=nan(4,3);
   for m=1:4
    for n=1:3
     z=C(C.Model==models(m+1) & C.Horizon==5 & abs(C.Radius-(.02+.02*n))<1e-10,:);
     counts(m,n)=sum(z.ValidCount);
    end
   end
   if all(counts(1:3,:)==30,'all') && all(counts(4,:)==22)
    text(ax,.06,32,'NAC-U / NAC-I / NAC-ITJ: 30/30','HorizontalAlignment','center','FontName',font,'FontSize',fs-5,'FontWeight','bold');
    text(ax,.06,24,'NAC-A: 22/30','HorizontalAlignment','center','FontName',font,'FontSize',fs-5,'FontWeight','bold','Color',colors(5,:));
   end
  end
  xlim(ax,[.037 .083]);
  xticks(ax,[.04 .06 .08]);
  axeslabels(ax,'Probe radius',yl{k});
  leg(ax);
  label(ax,k);
 end
 notes('T=5, three seeds. Complete-case means and sample SD for angular and position metrics; validity counts include all seeds. Radius dependence of complete-case membership should be checked in source table.');
end
function fig14()
 newfig(1800,1200); tl=gridlayout(2,2); axh=gobjects(1,3); for k=1:3, axh(k)=panel(tl,k); end; tags=models(2:5); for j=1:4, path=finalpath(tags(j),5,2026); logsrc(path); B=load(path,'hist'); assert(size(B.hist,1)==4000 && size(B.hist,2)==4); H=B.hist; writetable(array2table([(1:4000)' H],'VariableNames',{'Epoch','Total','PDE','IC','BC'}),fullfile(d,char(tags(j)+"_History.csv"))); for k=1:3, ax=axh(k); lineplot(ax,1:4000,movmedian(H(:,k),101),tags(j)); end; end
 for k=1:3, ax=axh(k); ax.YScale='log'; yl={'Total loss','PDE loss','IC loss'}; axeslabels(ax,'Physics epoch',yl{k}); leg(ax); label(ax,k); end
 C=csv(fullfile(pCk,'Checkpoint_Metrics.csv'),'Checkpoint_Metrics.csv'); ax=panel(tl,4); for tag=models(2:3), q=C(C.Model==tag,:); q=sortrows(q,'Epoch'); assert(~isempty(q)); lineplot(ax,q.Epoch,q.FinalRMSE,tag); end; axeslabels(ax,'Checkpoint epoch','Final field RMSE'); leg(ax); label(ax,4);
 notes('Training histories use 101-epoch moving median for readability. Raw histories saved. Adaptive batch losses are not fixed-validation losses. Checkpoint panel uses B08.2c audit for U/I only.');
end
function notes(txt), fid=fopen(fullfile(d,'Figure_Notes.txt'),'w'); assert(fid>=0); fprintf(fid,'%s\n',txt); fclose(fid); end
end
