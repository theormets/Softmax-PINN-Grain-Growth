function M03_5a_ThreeBenchmark_Publication_v3
% Publication postprocessing only. No training, no reference integration.
w=fileparts(fileparts(mfilename('fullpath')));
F=fullfile(w,'06_Figures'); R=fullfile(w,'05_Results'); A=fullfile(w,'04_Additional_Experiments');
files=[string(fullfile(F,'C03_2_3_Global_Kinetics_v2','20261208_195318_063','TimeSeries.csv')); ...
 string(fullfile(F,'C03_2_4_Triple_Junction','20261208_210334_682','TJ_TimeSeries.csv')); ...
 string(fullfile(R,'E03_Final','run_20261212_083543_194','E03_6_Physical.csv')); ...
 string(fullfile(A,'E03_Anisotropic_GB','E03_3_20261211_154718_478','E03_3_Physical.csv')); ...
 string(fullfile(R,'E03_Final','run_20261212_083543_194','E03_7_ThreeBenchmarks.csv'))];
assert(all(isfile(files)),'Missing verified source CSV');
T=readtable(files(1),'TextType','string'); J=readtable(files(2),'TextType','string');
P=readtable(files(3),'TextType','string'); B=readtable(files(4),'TextType','string'); V=readtable(files(5),'TextType','string');
P=P(P.Seed==2026 & ismember(P.Time,0:5),:);
B=sortrows(B(B.Case=="Ani04_201" & abs(B.Epsilon-.04)<1e-12 & B.N==201 & abs(B.dt-1e-4)<1e-12,:), 'Time');
assert(height(B)==6 && isequal(B.Time,(0:5)') && abs(B.Area(end)-.2467)<1e-10);
assert(abs(B.Energy(end)-B.Energy(1)+.001206087916312)<1e-10);
geom=["Circular","Elliptical","Anisotropic"]; names=["FDM","NAC-U","NAC-I","NAC-ITJ","NAC-A","Stationary"];
% Use the exact same schema as the earlier verified global-kinetics table.
cols={'Geometry','Model','Time','RMSE','InterfaceRMSE','Area','R2','Energy','StationaryRMSE'};
T=T(:,cols);
T=[T;table(repmat(geom(3),6,1),repmat(names(1),6,1),B.Time,zeros(6,1),zeros(6,1),B.Area,B.R2,B.Energy,nan(6,1),'VariableNames',cols)];
for i=2:4
 tag=replace(names(i),'-','_'); q=sortrows(P(P.Model==tag,:),{'Time','Side'});
 assert(height(q)==12 && isequal(q.Time,repelem((0:5)',2)) && isequal(q.Side,repmat([-1;1],6,1)) && all(q.Valid));
 for c=["RMSE","InterfaceRMSE","Area","Energy","RefEnergy"]
  v=q.(c); assert(all(isfinite(v)) && max(abs(v(1:2:end)-v(2:2:end)))<1e-10,'Duplicated global diagnostic mismatch');
 end
 u=q(1:2:end,:); assert(max(abs(u.RefEnergy-B.Energy))<1e-10,'Reference energy mismatch');
 T=[T;table(repmat(geom(3),6,1),repmat(names(i),6,1),u.Time,u.RMSE,u.InterfaceRMSE,u.Area,u.Area/pi,u.Energy,nan(6,1),'VariableNames',cols)];
 z=table(repmat(geom(3),12,1),repmat(names(i),12,1),q.Time,q.Side,q.TJx,q.TJy,q.TJAngleMAE,q.TJPositionError,logical(q.Valid),'VariableNames',{'Geometry','Model','Time','Side','TJx','TJy','AngleMAE','PositionError','Valid'});
 J.Valid=logical(J.Valid); J=[J;z(:,J.Properties.VariableNames)];
end
% Verify all 10 representative networks against the final matched inventory.
S=table(); H=table();
for g=1:3
 ref=getseries(T,geom(g),"FDM"); fr=polyfit(ref.Time,ref.Area/pi,1);
 for i=2:(5-(g~=1))
  q=getseries(T,geom(g),names(i)); fp=polyfit(q.Time,q.Area/pi,1);
  j=J(J.Geometry==geom(g)&J.Model==names(i),:); assert(height(j)==12 && all(j.Valid) && size(unique([j.Time j.Side],'rows'),1)==12 && all(ismember(j.Side,[-1 1])));
  ang=zeros(6,1); pos=ang;
  for k=1:6
   b=j.Time==k-1; assert(nnz(b)==2); ang(k)=mean(j.AngleMAE(b)); pos(k)=mean(j.PositionError(b));
  end
  values=[q.RMSE(end),q.InterfaceRMSE(end),100*abs(q.Area(end)-ref.Area(end))/ref.Area(end),100*abs(fp(1)-fr(1))/abs(fr(1)),mean(ang(2:end)),mean(pos(2:end))];
  metrics=["FinalRMSE","FinalInterfaceRMSE","FinalAreaRelativeErrorPct","R2SlopeErrorPct","MeanTJAngleMAE","MeanTJPositionError"];
  if i<=4
   for k=1:6
    b=V.Geometry==geom(g)&V.Model==replace(names(i),'-','_')&V.Seed==2026&V.Metric==metrics(k);
    assert(nnz(b)==1,'Missing final audit metric: %s',metrics(k));
    assert(abs(values(k)-V.Value(b))<1e-7*max(1,abs(V.Value(b))),'Final audit mismatch: %s %s %s',geom(g),names(i),metrics(k));
   end
  else
   assert(abs(values(1)-.01520)<6e-6 && abs(values(5)-7.61)<.015 && abs(values(6)-.007)<1e-5,'Adaptive diagnostic mismatch');
  end
  S=[S;table(geom(g),names(i),values(1),values(2),values(3),values(4),values(5),values(6),10,'VariableNames',{'Geometry','Model','FinalRMSE','FinalInterfaceRMSE','AreaErrorPct','SlopeErrorPct','MeanTJAngleMAE','MeanTJPositionError','ValidPositiveTimeTJ'})];
  H=[H;table(repmat(geom(g),6,1),repmat(names(i),6,1),(0:5)',ang,pos,'VariableNames',{'Geometry','Model','Time','AngleMAE','PositionError'})];
 end
end
assert(height(S)==10 && height(H)==60);
root=fullfile(w,'10_Final_Manuscript','02_Figures','Main','M03_5a_ThreeBenchmark_Publication_v3');
out=fullfile(root,char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); assert(~isfolder(out)); mkdir(out);
writetable(T,fullfile(out,'Global_TimeSeries.csv')); writetable(J,fullfile(out,'TJ_Individual.csv')); writetable(H,fullfile(out,'TJ_Pooled_TimeSeries.csv')); writetable(S,fullfile(out,'FinalMetrics.csv')); writetable(table(files,'VariableNames',{'SourcePath'}),fullfile(out,'Source_Paths.csv')); disp(S);
colors=[0 0 0;0 .447 .741;.850 .325 .098;.172 .550 .285;.494 .184 .556;.5 .5 .5];
styles={'--','-','-','-','-.',':'}; marks={'none','o','s','^','d','none'};
rowlabels={'Isotropic circular','Isotropic elliptical','Anisotropic circular'};
bases={'Fig06_Prediction_Errors_v6','Fig07_Physical_Evolution_v6','Fig08_Triple_Junction_v4'};
labels={{'Field RMSE','Interface RMSE'},{'Central-grain area','Energy change (\times 10^{-3})'},{'TJ angle MAE (°)','TJ position error'}};
for figid=1:3
 f=figure('Visible','off','Color','w','Units','pixels','Position',[20 20 1800 1760]); ax=gobjects(3,2);
 for g=1:3
  for k=1:2
   a=axes(f,'Units','normalized','Position',[.135+.445*(k-1),.705-.265*(g-1),.385,.215]); ax(g,k)=a; hold(a,'on');
   ids=2:(5-(g~=1)); if figid==2,ids=[1 ids];end
   for i=ids
    if figid==3
     q=getseries(H,geom(g),names(i)); c={'AngleMAE','PositionError'}; z=q.(c{k});
    else
     q=getseries(T,geom(g),names(i));
     if figid==1,c={'RMSE','InterfaceRMSE'};z=q.(c{k});else,c={'Area','Energy'};z=q.(c{k});if k==2,z=1000*(z-z(1));end,end
    end
    drawcurve(a,q.Time,z,i,colors,styles,marks);
   end
   if figid==1 && k==1 && g<3
    q=getseries(T,geom(g),"FDM"); drawcurve(a,q.Time,q.StationaryRMSE,6,colors,styles,marks);
   end
   set(a,'FontName','Times New Roman','FontSize',23,'LineWidth',1.2,'Box','on','TickDir','out','Layer','top');
   xlim(a,[-.12 5.12]);xticks(a,0:5);grid(a,'on');a.GridAlpha=.13;
   if g<3, a.XTickLabel=[];else,xlabel(a,'Time','FontSize',26,'FontWeight','bold');end
   if g==1
    ht=title(a,labels{figid}{k},'FontSize',23,'FontWeight','bold');
    set(ht,'Units','normalized','Position',[.5 1.12 0]);
   end
   % Put panel letters outside the data rectangle, in the top margin.
   text(a,.012,1.015,sprintf('(%c)',char(96+2*(g-1)+k)),'Units','normalized','FontName','Times New Roman','FontSize',20,'FontWeight','bold','VerticalAlignment','bottom','Clipping','off');
  end
  ra=axes(f,'Position',[.025 .705-.265*(g-1) .045 .215],'Visible','off','XLim',[0 1],'YLim',[0 1]);
  text(ra,.5,.5,rowlabels{g},'Rotation',90,'FontName','Times New Roman','FontSize',19,'FontWeight','bold','HorizontalAlignment','center','VerticalAlignment','middle','Clipping','off');
 end
 for k=1:2
  lims=zeros(3,2);for g=1:3,lims(g,:)=ylim(ax(g,k));end
  lim=[min(lims(:,1)),max(lims(:,2))]; if figid~=2,lim(1)=0;end
  if figid==1 && k==2,lim(2)=max(lim(2),.105);end
  if figid==2 && k==2,lim(2)=max(lim(2),.07);end
  for g=1:3
   a=ax(g,k); ylim(a,lim);
   if figid==1 && k==1, yticks(a,0:.02:.06);
   elseif figid==1 && k==2, yticks(a,0:.02:.10);
   elseif figid==2 && k==1, yticks(a,.23:.02:.29);
   elseif figid==2 && k==2, yticks(a,-2:.5:0);
   elseif figid==3 && k==1, yticks(a,0:5:25);
   elseif figid==3 && k==2, yticks(a,0:.02:.06); end
  end
 end
 % Explicit legend slots, evenly distributed over a dedicated full-width band.
 if figid==1,ids=2:6;elseif figid==2,ids=1:5;else,ids=2:5;end
 la=axes(f,'Units','normalized','Position',[.075 .035 .88 .065], ...
     'Visible','off','XLim',[0 1],'YLim',[0 1]); hold(la,'on');
 n=numel(ids);
 for j=1:n
  i=ids(j); x=(j-1)/n+.025;
  plot(la,[x x+.043],[.5 .5],'Color',colors(i,:), ...
      'LineStyle',styles{i},'LineWidth',3.2,'Clipping','off');
  if ~strcmp(marks{i},'none')
   plot(la,x+.0215,.5,'Color',colors(i,:),'Marker',marks{i}, ...
       'LineStyle','none','MarkerSize',10,'MarkerFaceColor','w','LineWidth',1.8);
  end
  text(la,x+.052,.5,char(names(i)),'FontName','Times New Roman', ...
      'FontSize',25,'Interpreter','none','VerticalAlignment','middle','Clipping','off');
 end
 % Export full canvas rather than tight crop, preserving outer white margins.
 drawnow; b=fullfile(out,bases{figid});
 set(f,'PaperUnits','inches','PaperPositionMode','manual', ...
     'PaperSize',[12 11.7333333333],'PaperPosition',[0 0 12 11.7333333333], ...
     'InvertHardcopy','off');
 print(f,[b '.png'],'-dpng','-r600');
 print(f,[b '.tiff'],'-dtiff','-r600');
 print(f,[b '.pdf'],'-dpdf','-painters');
 savefig(f,[b '.fig']);close(f);
end
fid=fopen(fullfile(out,'Verification.txt'),'w');fprintf(fid,'PASS: all nine matched seed-2026 networks checked against E03 final metrics; adaptive representative checked; two TJ observations per time; anisotropic reference area and energy checked. Stationary comparator isotropic only. No retraining.\n');fclose(fid);
fprintf('===== M03.5a COMPLETED SUCCESSFULLY =====\nOutput: %s\n',out);
end
function q=getseries(T,g,m)
q=sortrows(T(T.Geometry==g&T.Model==m,:),'Time');assert(height(q)==6 && isequal(q.Time,(0:5)'),'Missing or duplicate time series');
end
function h=drawcurve(a,t,z,i,C,S,M)
h=plot(a,t,z,'Color',C(i,:),'LineStyle',S{i},'Marker',M{i},'LineWidth',3.2,'MarkerSize',9,'MarkerFaceColor','w');
end
