function C03_2_5_CrossGeometry
% Read-only figure reconstruction from final E01 report, sections 4 and 5.
% Rounded published values; original full precision CSV remains authoritative.
w=fileparts(fileparts(mfilename('fullpath')));
assert(isfolder(fullfile(w,'06_Figures')),'Save in 03_Verified_Scripts');
out=fullfile(w,'06_Figures','C03_2_5_CrossGeometry',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
geom=["Circular","Elliptical"]; names=["NAC-U","NAC-I","NAC-ITJ"];
metrics=["FieldRMSE","InterfaceRMSE","AreaErrorPct","SlopeErrorPct","TJAngleMAE","TJPositionError"];
mu=cat(3,[.01958 .01413 .02508;.07169 .05194 .09167;2 .71 10.31;12.15 4.50 61.62;13.10 10.22 7.59;.02222 .01959 .00510],[.02679 .01734 .02957;.09476 .06277 .10496;3.83 1.82 11.73;26.28 11.64 70.67;15.75 11.83 7.98;.03236 .02166 .00762]);
sd=cat(3,[.00220 .00208 .00453;.00801 .00761 .01627;.51 .51 2.17;3.52 3.90 12.92;.49 .34 .64;.00311 .00195 .00124],[.00577 .00468 .00883;.01926 .01662 .03008;2.27 .64 4.54;14.96 7.39 26.51;.29 .65 1.62;.00523 .00699 .00359]);
C=[.01774 .06495 1.64 9.34 13.08 .02369;.01217 .04481 .12 .52 9.83 .01829;.01986 .07289 7.80 46.71 6.95 .00376;.02202 .08054 1.77 11.02 13.60 .02432;.01631 .05996 .99 4.65 10.41 .02183;.02756 .10055 11.50 68.58 7.60 .00534;.01899 .06957 2.59 16.10 12.61 .01864;.01390 .05105 1.03 8.33 10.42 .01867;.02783 .10157 11.62 69.56 8.22 .00621];
E=[.02263 .08076 3.16 22.62 15.73 .02929;.01283 .04672 1.89 10.69 11.13 .01488;.01949 .07059 6.49 40.29 6.12 .00510;.03339 .11672 6.37 42.73 16.04 .03840;.02218 .07990 2.42 19.45 12.42 .02884;.03598 .12647 14.25 82.55 9.06 .01173;.02437 .08680 1.97 13.49 15.47 .02939;.01701 .06169 1.15 4.76 11.95 .02126;.03323 .11783 14.46 89.16 8.76 .00604];
D=cat(3,C,E); T=table(); I=table();
for g=1:2
 for m=1:3
  v=D(m:3:9,:,g); assert(all(abs(mean(v,1)-mu(:,m,g)') <= [.000015 .000015 .015 .015 .015 .000015]));
  for k=1:6
   T=[T;table(geom(g),names(m),metrics(k),mu(k,m,g),sd(k,m,g),'VariableNames',{'Geometry','Model','Metric','Mean','SD'})];
  end
 end
 q=array2table(D(:,:,g),'VariableNames',cellstr(metrics)); q=addvars(q,repmat(geom(g),9,1),repelem((2026:2028)',3),repmat(names',3,1),'Before',1,'NewVariableNames',{'Geometry','Seed','Model'}); I=[I;q];
end
writetable(T,fullfile(out,'Reported_MeanSD.csv')); writetable(I,fullfile(out,'Reported_Individual.csv'));
P=table(metrics',["I vs U";"I vs U";"I vs U";"I vs U";"ITJ vs I";"ITJ vs I"],[28.04;27.73;65.67;66.81;25.81;73.92],[2.92;2.89;24.60;24.35;4.27;6.51],[35.69;34.21;47.95;57.30;32.91;65.56],[6.80;7.00;12.13;6.46;10.45;6.13],'VariableNames',{'Metric','Comparison','CircularMeanPct','CircularSDPct','EllipticalMeanPct','EllipticalSDPct'}); writetable(P,fullfile(out,'Reported_PairedEffects.csv'));
colors=[.12 .39 .70;.12 .55 .29;.52 .27 .65]; yl={'Field RMSE','Interface RMSE','Area error (%)','Kinetic slope error (%)','TJ angle MAE (deg)','TJ position error'};
f=figure('Visible','off','Color','w','Units','pixels','Position',[30 30 2100 1450]);
for k=1:6
 row=floor((k-1)/3); col=mod(k-1,3); a=axes(f,'Position',[.085+.31*col,.58-.40*row,.245,.31]); hold(a,'on');
 for m=1:3
  x=[1 2]+(m-2)*.24; y=reshape(mu(k,m,:),1,2); s=reshape(sd(k,m,:),1,2);
  bar(a,x,y,.21,'FaceColor',colors(m,:),'EdgeColor','none');
  errorbar(a,x,y,s,'k','LineStyle','none','LineWidth',1.7,'CapSize',9);
  for g=1:2
   scatter(a,x(g)+[-.045 0 .045],D(m:3:9,k,g)',30,'w','filled','MarkerEdgeColor','k','LineWidth',.8);
  end
 end
 set(a,'FontName','Times New Roman','FontSize',21,'LineWidth',1.1,'Box','on','TickDir','out','XTick',[1 2],'XTickLabel',cellstr(geom));
 xlim(a,[.5 2.5]); ymax=max([reshape(mu(k,:,:)+sd(k,:,:),1,[]),reshape(D(:,k,:),1,[])]); ylim(a,[0 1.15*ymax]); ylabel(a,yl{k}); title(a,sprintf('(%c)',char(96+k)),'FontSize',24,'FontWeight','bold');
end
ax=axes(f,'Position',[.21 .035 .62 .07],'Visible','off','XLim',[0 1],'YLim',[0 1]); hold(ax,'on');
for m=1:3
 x=(m-1)/3+.02; rectangle(ax,'Position',[x .33 .045 .34],'FaceColor',colors(m,:),'EdgeColor','none'); text(ax,x+.06,.5,names(m),'FontName','Times New Roman','FontSize',23,'VerticalAlignment','middle');
end
b=fullfile(out,'Fig09_MultiSeed_Comparison'); exportgraphics(f,[b '.pdf'],'ContentType','vector'); exportgraphics(f,[b '.png'],'Resolution',600); exportgraphics(f,[b '.tiff'],'Resolution',600); savefig(f,[b '.fig']); close(f);
fid=fopen(fullfile(out,'Figure_Notes.txt'),'w'); fprintf(fid,'Source: E01_Final_Verified_Master_Research_Record, sections 4 and 5. Rounded reported means, sample SDs, individual values and paired effects. White dots are individual seeds, horizontally offset for visibility only. No retraining or recomputation from full precision CSV.\n'); fclose(fid); fprintf('Outputs: %s\n',out);
end
