function C03_2_6_Regional_Errors
% Publication figures from rounded final E02 research record, sections 3-4.
% No training, no changes to original results. Full precision E02 CSV authoritative.
w=fileparts(fileparts(mfilename('fullpath')));
assert(isfolder(fullfile(w,'06_Figures')),'Save script in 03_Verified_Scripts');
out=fullfile(w,'06_Figures','C03_2_6_Regional_Errors',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))); mkdir(out);
g=["Circular","Elliptical"]; m=["NAC-U","NAC-I","NAC-ITJ"]; r=["Bulk","Non-TJ interface","TJ neighbourhood"];
mu=cat(3,[.00609 .00418 .00812;.06023 .04181 .09525;.14793 .11656 .01947],[.01017 .00554 .01120;.07705 .05296 .10840;.21130 .12972 .03945]);
sd=cat(3,[.00076 .00065 .00169;.01117 .00781 .01723;.02183 .01300 .01033],[.00299 .00173 .00430;.01974 .00999 .03194;.02657 .05549 .02233]);
% Rows are models, columns are regions, pages are geometries.
S=cat(3,[8.99 58.78 32.23;8.13 54.21 37.65;9.71 89.75 .54],[13.18 51.90 34.92;9.39 61.30 29.31;12.90 85.34 1.76]);
N=[37667 2514 220;37621 2560 220]; assert(all(sum(N,2)==40401)); assert(all(abs(sum(S,2)-100)<.02,'all'));
T=table(); F=table();
for j=1:2
 for i=1:3
  for k=1:3
   T=[T;table(g(j),m(i),r(k),mu(k,i,j),sd(k,i,j),N(j,k),'VariableNames',{'Geometry','Model','Region','MeanRMSE','SampleSD','Nodes'})];
   F=[F;table(g(j),m(i),r(k),S(i,k,j),'VariableNames',{'Geometry','Model','Region','MeanSSEPercent'})];
  end
 end
end
writetable(T,fullfile(out,'Reported_RegionalRMSE.csv')); writetable(F,fullfile(out,'Reported_SSE_Fractions.csv'));
P=table(["I vs U";"I vs U";"ITJ vs I";"ITJ vs I"],[r(1);r(2);r(3);r(2)],[31.55;30.57;82.90;-128.31],[45.60;30.52;63.18;-102.48],'VariableNames',{'Comparison','Region','CircularReductionPct','EllipticalReductionPct'}); writetable(P,fullfile(out,'Reported_PairedEffects.csv'));
colors=[.12 .39 .70;.12 .55 .29;.52 .27 .65];
f=figure('Visible','off','Color','w','Units','pixels','Position',[30 30 1800 760]);
for k=1:3
 a=axes(f,'Position',[.085+.31*(k-1),.24,.245,.64]); hold(a,'on');
 for i=1:3
  x=[1 2]+(i-2)*.24; y=reshape(mu(k,i,:),1,2); s=reshape(sd(k,i,:),1,2);
  bar(a,x,y,.21,'FaceColor',colors(i,:),'EdgeColor','none'); errorbar(a,x,y,s,'k','LineStyle','none','LineWidth',1.8,'CapSize',9);
 end
 set(a,'FontName','Times New Roman','FontSize',21,'LineWidth',1.1,'Box','on','TickDir','out','XTick',[1 2],'XTickLabel',cellstr(g));
 xlim(a,[.5 2.5]); ylim(a,[0 1.15*max(mu(k,:,:)+sd(k,:,:),[],'all')]); ylabel(a,'Regional RMSE'); title(a,sprintf('(%c) %s',char(96+k),char(r(k))),'FontSize',23,'FontWeight','bold');
end
legendrow(f,m,colors); saveall(f,out,'Fig10_Regional_Errors');
% Supplementary SSE shares: region colours distinct from model colours.
f=figure('Visible','off','Color','w','Units','pixels','Position',[30 30 1800 820]); rc=[.65 .69 .73;.86 .47 .18;.24 .61 .65];
for j=1:2
 a=axes(f,'Position',[.09+.48*(j-1),.24,.38,.65]); hold(a,'on'); b=bar(a,1:3,S(:,:,j),'stacked','BarWidth',.65);
 for k=1:3, b(k).FaceColor=rc(k,:); b(k).EdgeColor='none'; end
 set(a,'FontName','Times New Roman','FontSize',21,'LineWidth',1.1,'Box','on','TickDir','out','XTick',1:3,'XTickLabel',cellstr(m)); xlim(a,[.4 3.6]); ylim(a,[0 100]); yticks(a,0:20:100); ylabel(a,'Mean SSE contribution (%)'); title(a,sprintf('(%c) %s',char(96+j),char(g(j))),'FontSize',23,'FontWeight','bold');
end
legendrow(f,r,rc); saveall(f,out,'FigS_Regional_SSE');
fid=fopen(fullfile(out,'Figure_Notes.txt'),'w'); fprintf(fid,'Final E02 record, sections 3-4; t=5; n=3; rounded reported means and sample SD. SSE shares are reported mean percentages, not ratios reconstructed from mean RMSE. No individual seed data or full precision CSV recomputation. Negative paired reduction denotes increased error.\n'); fclose(fid); fprintf('Outputs: %s\n',out);
end
function legendrow(f,names,colors)
a=axes(f,'Position',[.14 .025 .72 .10],'Visible','off','XLim',[0 1],'YLim',[0 1]); hold(a,'on');
for i=1:3
 x=(i-1)/3+.015; rectangle(a,'Position',[x .33 .035 .34],'FaceColor',colors(i,:),'EdgeColor','none'); text(a,x+.05,.5,names(i),'FontName','Times New Roman','FontSize',21,'VerticalAlignment','middle');
end
end
function saveall(f,out,name)
b=fullfile(out,name); exportgraphics(f,[b '.pdf'],'ContentType','vector'); exportgraphics(f,[b '.png'],'Resolution',600); exportgraphics(f,[b '.tiff'],'Resolution',600); savefig(f,[b '.fig']); close(f);
end
