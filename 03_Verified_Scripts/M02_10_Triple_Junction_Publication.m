function M02_10_Triple_Junction_Publication
% Read-only postprocessing. Save in 03_Verified_Scripts.
w=fileparts(fileparts(mfilename('fullpath')));
R=fullfile(w,'05_Results'); A=fullfile(w,'04_Additional_Experiments');
cp=fullfile(R,'B10_5_Final_Physical_Validation','20261205_153353_104','TJ_RadiusSensitivity.csv');
ep=fullfile(A,'E01_Elliptical_Benchmark','20261206_130942_125','seed_2026');
C=readtable(cp,'TextType','string'); tags=["FDM","NAC_U","NAC_I","NAC_ITJ","NAC_A"];
geom=["Circular","Elliptical"]; names=replace(tags,'_','-');
colors=[
    0.000 0.000 0.000
    0.000 0.447 0.741
    0.850 0.325 0.098
    0.172 0.550 0.285
    0.494 0.184 0.556
];
styles={'--','-','-','-','-.'}; marks={'none','o','s','^','d'};
T=table(); S=table(); paths=string(cp);
for g=1:2
 for i=1:5-(g==2)
  if g==1
   H=5; seed=2026; if i==1,H=20;seed=0;end
   q=C(C.Model==tags(i)&C.Horizon==H&C.Seed==seed&abs(C.Radius-.06)<1e-10&ismember(C.Time,0:5),:);
   x=q.TJx;y=q.TJy;ae=q.AngleMAE;pe=q.PositionError;valid=logical(q.Valid);
  else
   j=max(i,2); path=fullfile(ep,tags(j)+"_Physical.csv");
   paths(end+1,1)=string(path); q=readtable(path,'TextType','string');
   assert(all(q.Model==tags(j))); q=q(ismember(q.Time,0:5),:);
   if i==1,x=q.RefTJx;y=q.RefTJy;ae=zeros(height(q),1);pe=ae;else,x=q.TJx;y=q.TJy;ae=q.TJAngleMAE;pe=q.TJPositionError;end
   valid=logical(q.Valid); % all seed-2026 elliptical pairs verified valid
  end
  assert(height(q)==12 && size(unique([q.Time q.Side],'rows'),1)==12 && all(ismember(q.Side,[-1 1])),'Missing or duplicate TJ rows');
  assert(all(valid),'Unexpected invalid representative TJ measurement');
  assert(all(isfinite([x y ae pe]),'all'));
  z=table(repmat(geom(g),12,1),repmat(names(i),12,1),q.Time,q.Side,x,y,ae,pe,valid,'VariableNames',{'Geometry','Model','Time','Side','TJx','TJy','AngleMAE','PositionError','Valid'});
  T=[T;sortrows(z,{'Time','Side'})];
  if i>1
   b=z.Time>0 & z.Valid; S=[S;table(geom(g),names(i),mean(ae(b)),mean(pe(b)),nnz(b),'VariableNames',{'Geometry','Model','MeanAngleMAE','MeanPositionError','ValidCount'})];
  end
 end
end
assert(all(abs(S.MeanAngleMAE-[13.08;9.83;6.95;7.61;15.726689;11.129448;6.1232396])<.015),'Angle summary mismatch');
assert(all(abs(S.MeanPositionError-[.02369;.01829;.00376;.00700;.029285537;.014884665;.0051002282])<1e-5),'Position summary mismatch');
out=fullfile(w,'10_Final_Manuscript','02_Figures','Main','M02_10_Triple_Junction',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));mkdir(out);
writetable(T,fullfile(out,'TJ_TimeSeries.csv'));writetable(S,fullfile(out,'TJ_Summary.csv'));writetable(table(unique(paths)),fullfile(out,'Source_Paths.csv'));disp(S);
for figid=1:2
 f=figure('Visible','off','Color','w','Units','pixels','Position',[30 30 1800 1380]); ax=gobjects(2,2);
 for g=1:2
  for k=1:2
   a=axes(f,'Position',[.105+.455*(k-1),.600-.425*(g-1),.375,.310]);ax(g,k)=a;hold(a,'on');
   ids=1:5-(g==2);if figid==1,ids=ids(2:end);end
   for i=ids
    q=T(T.Geometry==geom(g)&T.Model==names(i),:);tt=(0:5)'; v=nan(6,1);
    for j=1:6
     b=q.Time==tt(j)&q.Valid;
     if figid==1
      if nnz(b)==2,if k==1,v(j)=mean(q.AngleMAE(b));else,v(j)=mean(q.PositionError(b));end,end
     else
      b=b&q.Side==(3-2*k);if nnz(b)==1,v(j)=q.TJy(b);end
     end
    end
    plot(a,tt,v,'Color',colors(i,:),'LineStyle',styles{i},'Marker',marks{i},'LineWidth',3.5, ...
        'MarkerSize',10, ...
        'MarkerFaceColor','w');
   end
   if figid==1,yl={'TJ angle MAE (°)','TJ position error'};else,yl={'Upper TJ y-coordinate','Lower TJ y-coordinate'};end
   style(a);

   xlabel(a,'Time', ...
       'FontSize',29, ...
       'FontWeight','bold');

   ylabel(a,yl{k}, ...
       'FontSize',29, ...
       'FontWeight','bold');

   xlim(a,[-.1 5.1]);
   xticks(a,0:5);
   title(a,sprintf('(%c) %s',char(96+2*(g-1)+k),char(geom(g))),'FontSize',29,'FontWeight','bold');
  end
 end
 for k=1:2
  u=ylim(ax(1,k));v=ylim(ax(2,k));lim=[min(u(1),v(1)),max(u(2),v(2))];if figid==1,lim(1)=0;end
  ylim(ax(1,k),lim);ylim(ax(2,k),lim);
 end
 if figid==1,ids=2:5;base='Fig08_Triple_Junction';else,ids=1:5;base='FigS_TJ_Migration';end
 shared(f,ids,names,colors,styles,marks);exportall(f,out,base);
end
% Rounded verified E02 report values (mean and sample SD, degrees).
% No radius recomputation or training. Source: E02 final record, section 4.
r=[.04 .06 .08 .10]';
mu=cat(3,[10.83 8.34 6.03;13.10 10.22 7.59;14.16 11.33 8.82;14.25 11.70 9.56],[13.69 9.94 6.49;15.75 11.83 7.98;16.59 12.97 9.24;16.49 13.30 10.06]);
sd=cat(3,[.49 .26 .56;.49 .34 .64;.43 .38 .66;.36 .40 .69],[.47 .58 1.37;.29 .65 1.62;.28 .68 1.81;.33 .75 2.04]);
f=figure('Visible','off','Color','w','Units','pixels','Position',[30 30 1800 880]);
for g=1:2
 a=axes(f,'Position',[.105+.455*(g-1),.245,.375,.635]);hold(a,'on');
 for i=1:3
  errorbar(a,r,mu(:,i,g),sd(:,i,g),'Color',colors(i+1,:),'LineStyle',styles{i+1},'Marker',marks{i+1},'LineWidth',3.5, ...
        'MarkerSize',10, ...
        'MarkerFaceColor','w', ...
        'CapSize',12);
 end
 style(a);

 xlabel(a,'TJ diagnostic radius', ...
     'FontSize',29, ...
     'FontWeight','bold');

 ylabel(a,'TJ angle MAE (°)', ...
     'FontSize',29, ...
     'FontWeight','bold');

 xticks(a,r);xlim(a,[.035 .105]);ylim(a,[0 19]);title(a,sprintf('(%c) %s',char(96+g),char(geom(g))),'FontSize',29,'FontWeight','bold');
 writetable(array2table([r mu(:,:,g) sd(:,:,g)],'VariableNames',{'Radius','U_Mean','I_Mean','ITJ_Mean','U_SD','I_SD','ITJ_SD'}),fullfile(out,char(geom(g)+"_Radius_Reported.csv")));
end
shared(f,2:4,names,colors,styles,marks);exportall(f,out,'FigS_TJ_RadiusSensitivity');
fid=fopen(fullfile(out,'Figure_Notes.txt'),'w');fprintf(fid,'Seed 2026, T=5, radius .06. Positive-time summary; time series include t=0. Radius figure uses rounded E02 final record section 4 means and sample SD, three seeds. No retraining.\n');fclose(fid);fprintf('Outputs: %s\n',out);
end
function style(a)
set(a, ...
    'FontName','Times New Roman', ...
    'FontSize',26, ...
    'LineWidth',1.3, ...
    'Box','on', ...
    'TickDir','out');

grid(a,'on');

a.GridAlpha=0.15;
a.GridColor=[0.45 0.45 0.45];
end
function shared(f,ids,names,colors,styles,marks)

a=axes(f, ...
    'Units','normalized', ...
    'Position',[.055 .025 .91 .070], ...
    'Visible','off', ...
    'XLim',[0 1], ...
    'YLim',[0 1]);

hold(a,'on');

for j=1:numel(ids)

    i=ids(j);

    x=(j-1)/numel(ids)+.012;

    plot(a,[x x+.060],[.5 .5], ...
        'Color',colors(i,:), ...
        'LineStyle',styles{i}, ...
        'LineWidth',3.5, ...
        'Clipping','off');

    if ~strcmp(marks{i},'none')

        plot(a,x+.030,.5, ...
            'Color',colors(i,:), ...
            'Marker',marks{i}, ...
            'LineStyle','none', ...
            'MarkerFaceColor','w', ...
            'LineWidth',1.8, ...
            'MarkerSize',11, ...
            'Clipping','off');

    end

    text(a,x+.073,.5,char(names(i)), ...
        'FontName','Times New Roman', ...
        'FontSize',28, ...
        'FontWeight','normal', ...
        'VerticalAlignment','middle', ...
        'Interpreter','none', ...
        'Clipping','off');

end

axis(a,'off');

end

function exportall(f,out,b)
exportgraphics(f,fullfile(out,[b '.pdf']),'ContentType','vector','BackgroundColor','white');exportgraphics(f,fullfile(out,[b '.png']),'Resolution',600);exportgraphics(f,fullfile(out,[b '.tiff']),'Resolution',600);savefig(f,fullfile(out,[b '.fig']));close(f);
end
