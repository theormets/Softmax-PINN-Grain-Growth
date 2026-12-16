function M02_9_Global_Kinetics_Publication
% Read-only figure generation from verified final snapshots. Save in 03_Verified_Scripts.
w=fileparts(fileparts(mfilename('fullpath')));
assert(isfolder(fullfile(w,'05_Results')),'Place script in 03_Verified_Scripts');
A=fullfile(w,'04_Additional_Experiments'); R=fullfile(w,'05_Results');
C=load(fullfile(A,'B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat'),'p','x','y','times','result');
epath=fullfile(A,'E01_Elliptical_Benchmark','20261206_130942_125');
E=load(fullfile(epath,'NAC_Ellipse_Reference.mat'),'p','x','y','times','refs');
M=readtable(fullfile(R,'B10_1_Final_Inventory','20261205_151456_064','Model_Inventory.csv'),'TextType','string');
assert(height(M)==19 && all(M.InventoryPass));
assert(C.p.L==5 && E.p.L==5 && abs(C.p.kappa-.0004)<1e-12 && abs(E.p.kappa-.0004)<1e-12);
assert(isequal(double(C.x),double(E.x)) && isequal(double(C.y),double(E.y)),'Grid mismatch');
x=C.x; y=C.y; ts=0:5; tags=["NAC_U","NAC_I","NAC_ITJ","NAC_A"]; names={'FDM','NAC-U','NAC-I','NAC-ITJ','NAC-A'};
D=cell(2,5,6); paths=strings(0,1); G=[]; Model=strings(0,1); Time=[]; RMSE=[]; Area=[];
for g=1:2
 if g==1, ref=C.result.snapshots; tt=C.times; nm=4; else, ref=E.refs; tt=E.times; nm=3; end
 for j=1:6, D{g,1,j}=at(ref,tt,ts(j)); end
 for i=1:nm
  if g==1
   q=M.Model==tags(i)&M.Horizon==5&M.Seed==2026; assert(nnz(q)==1); path=M.FinalPath(q);
  else
   path=fullfile(epath,'seed_2026',tags(i)+"_Final.mat");
  end
  paths(end+1,1)=string(path); B=load(path,'snaps','times','x','y');
  assert(isequal(double(B.x),double(x))&&isequal(double(B.y),double(y)));
  for j=1:6, D{g,i+1,j}=at(B.snaps,B.times,ts(j)); end
 end
end

% Recompute diagnostics from the same stored arrays used for Section 4.2.
out=fullfile(w,'10_Final_Manuscript','02_Figures','Main','M02_9_Global_Kinetics',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
T=table(); S=table();
for g=1:2
 if g==1, p=C.p; else, p=E.p; end
 geom=["Circular","Elliptical"]; nm=5-(g==2);
 for i=1:nm
  for j=1:6
   U=D{g,i,j}; V=D{g,1,j}; assert(isequal(size(U),[201 201 3])&&all(isfinite(U),'all'));
   assert(max(abs(sum(U,3)-1),[],'all')<1e-5);
   [~,lab]=max(U,[],3); Q=sort(V,3,'descend'); mask=Q(:,:,2)>=.1;
   Z=mean((U-V).^2,3); area=nnz(lab==1)*p.dx*p.dy;
   st=sqrt(mean((V-D{g,1,1}).^2,'all'));
   row=table(geom(g),string(names{i}),ts(j),sqrt(mean(Z,'all')),sqrt(mean(Z(mask))),area,area/pi,energy(U,p),st, ...
    'VariableNames',{'Geometry','Model','Time','RMSE','InterfaceRMSE','Area','R2','Energy','StationaryRMSE'});
   T=[T;row];
  end
 end
 ref=T(T.Geometry==geom(g)&T.Model=="FDM",:); f=polyfit(ref.Time,ref.R2,1);
 assert(abs(ref.Area(end)-.2435)<1e-10);
 for i=2:nm
  q=T(T.Geometry==geom(g)&T.Model==string(names{i}),:); fit=polyfit(q.Time,q.R2,1);
  v=table(geom(g),string(names{i}),q.RMSE(end),q.InterfaceRMSE(end),q.Area(end),100*abs(q.Area(end)-ref.Area(end))/ref.Area(end),fit(1),100*abs(fit(1)-f(1))/abs(f(1)),100*(q.Energy(1)-q.Energy(end))/(ref.Energy(1)-ref.Energy(end)),100*(1-q.RMSE(end)/q.StationaryRMSE(end)), ...
   'VariableNames',{'Geometry','Model','FinalRMSE','FinalInterfaceRMSE','FinalArea','AreaErrorPct','Slope','SlopeErrorPct','EnergyCapturePct','StationaryReductionPct'});
  S=[S;v];
 end
end
assert(all(abs(S.FinalRMSE-[.01774;.01217;.01986;.01520;.022627565;.012828665;.019489736])<6e-6),'Final RMSE differs from records');
assert(all(abs(S.FinalArea-[.2395;.2432;.2625;.2564;.2358;.2481;.2593])<1e-9),'Area mismatch');
writetable(T,fullfile(out,'TimeSeries.csv')); writetable(S,fullfile(out,'FinalMetrics.csv')); writetable(table(paths),fullfile(out,'Model_Source_Paths.csv')); disp(S);
% Compare with independent circular physical diagnostics before plotting.
P=readtable(fullfile(R,'B10_5_Final_Physical_Validation','20261205_153353_104','Physical_TimeSeries.csv'),'TextType','string');
for i=1:5
 tag="FDM"; H=20; seed=0; if i>1, tag=tags(i-1); H=5; seed=2026; end
 q=P(P.Model==tag&P.Horizon==H&P.Seed==seed&ismember(P.Time,ts),:); q=sortrows(q,'Time');
 u=T(T.Geometry=="Circular"&T.Model==string(names{i}),:);
 assert(height(q)==6 && max(abs(q.Energy-u.Energy))<1e-9,'Circular energy mismatch');
end
assert(abs(T.Energy(T.Geometry=="Elliptical"&T.Model=="FDM"&T.Time==5)+.9832576444)<1e-9);
colors=[
    0.000 0.000 0.000
    0.000 0.447 0.741
    0.850 0.325 0.098
    0.172 0.550 0.285
    0.494 0.184 0.556
    0.500 0.500 0.500
];
styles={'--','-','-','-','-.',':'}; marks={'none','o','s','^','d','none'};
for figid=1:2
 f=figure('Visible','off','Color','w','Units','pixels','Position',[30 30 1800 1380]);
 ax=gobjects(2,2); h=gobjects(1,6);
 for g=1:2
  for k=1:2
   ax(g,k)=axes(f,'Position',[.105+.455*(k-1), .600-.425*(g-1), .375,.310]); a=ax(g,k); hold(a,'on');
   nm=5-(g==2);
   if figid==1, ids=2:nm; cols={'RMSE','InterfaceRMSE'}; yl={'Field RMSE','Interface RMSE'};
   else, ids=1:nm; cols={'Area','Energy'}; yl={'Central grain area','Energy change (\times10^{-3})'}; end
   for i=ids
    q=T(T.Geometry==geom(g)&T.Model==string(names{i}),:); z=q.(cols{k}); if figid==2&&k==2, z=1000*(z-z(1)); end
    hh=plot(a,q.Time,z,'Color',colors(i,:),'LineStyle',styles{i},'Marker',marks{i},'LineWidth',3.5, ...
        'MarkerSize',10, ...
        'MarkerFaceColor','w', ...
        'DisplayName',names{i});
    if g==1&&k==1,h(i)=hh;end
   end
   if figid==1&&k==1
    q=T(T.Geometry==geom(g)&T.Model=="FDM",:); hh=plot(a,q.Time,q.StationaryRMSE,':','Color',colors(6,:),'LineWidth',3.2,'DisplayName','Stationary'); if g==1,h(6)=hh;end
   end
   set(a, ...
       'FontName','Times New Roman', ...
       'FontSize',26, ...
       'LineWidth',1.3, ...
       'Box','on', ...
       'TickDir','out');

   xlim(a,[-.1 5.1]);
   xticks(a,0:5);

   xlabel(a,'Time', ...
       'FontSize',29, ...
       'FontWeight','bold');

   ylabel(a,yl{k}, ...
       'FontSize',29, ...
       'FontWeight','bold');

   grid(a,'on');
   a.GridAlpha=0.15;
   a.GridColor=[0.45 0.45 0.45];
   title(a,sprintf('(%c) %s',char(96+(g-1)*2+k),geom(g)),'FontSize',29,'FontWeight','bold');
  end
 end
 % Shared ordinate limits within each metric column for direct geometry comparison.
 for k=1:2
  l1=ylim(ax(1,k)); l2=ylim(ax(2,k)); lim=[min(l1(1),l2(1)),max(l1(2),l2(2))]; if figid==1,lim(1)=0;end
  ylim(ax(1,k),lim); ylim(ax(2,k),lim);
 end
 if figid==1, ids=2:6; base='Fig06_Prediction_Errors'; else, ids=1:5; base='Fig07_Physical_Evolution'; end
 % Explicit shared legend: evenly spaced entries, independent of axes layout.
 la=axes(f,'Units','normalized','Position',[.055 .025 .91 .065], ...
     'Visible','off','XLim',[0 1],'YLim',[0 1]); hold(la,'on');
 for j=1:numel(ids)
    i=ids(j); xx=(j-1)/numel(ids)+.012;
    plot(la,[xx xx+.055],[.5 .5],'Color',colors(i,:), ...
        'LineStyle',styles{i},'LineWidth',3.5,'Clipping','off');
    if ~strcmp(marks{i},'none')
       plot(la,xx+.0275,.5,'LineStyle','none','Marker',marks{i}, ...
           'Color',colors(i,:), ...
           'MarkerSize',11, ...
           'MarkerFaceColor','w', ...
           'LineWidth',1.8);
    end
    if i==6, lab='Stationary'; else, lab=names{i}; end
    text(la,xx+.067,.5,lab,'FontName','Times New Roman', ...
        'FontSize',28, ...
        'FontWeight','normal', ...
        'VerticalAlignment','middle','Interpreter','none','Clipping','off');
 end
 axis(la,'off');
 drawnow;
 exportgraphics(f,fullfile(out,[base '.pdf']),'ContentType','vector'); exportgraphics(f,fullfile(out,[base '.png']),'Resolution',600); exportgraphics(f,fullfile(out,[base '.tiff']),'Resolution',600); savefig(f,fullfile(out,[base '.fig'])); close(f);
end
fprintf('Completed: %s\n',out);
end
function U=at(sn,tt,t)
 k=find(abs(tt-t)<1e-8); assert(isscalar(k)); U=double(sn{k});
end
function v=energy(E,p)
 b=-p.A/2*sum(E.^2,3)+p.B/4*sum(E.^4,3);
 for i=1:3, for j=i+1:3, b=b+E(:,:,i).^2.*E(:,:,j).^2; end,end
 v=p.dx*p.dy*(sum(b,'all')+p.kappa/2*(sum((diff(E,1,2)/p.dx).^2,'all')+sum((diff(E,1,1)/p.dy).^2,'all')));
end
