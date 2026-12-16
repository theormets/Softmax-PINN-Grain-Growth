function C01_1_Physical_Configuration_v3
% Publication figure from verified B07.3 saved initial field; no simulation.
% Edit settings and annotation coordinates below, then rerun.
work=fileparts(fileparts(mfilename('fullpath')));
ref=fullfile(work,'04_Additional_Experiments','B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat');
out=fullfile(work,'06_Figures','C01_1_Physical_Configuration',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
S=load(ref,'p','x','y','times','result'); p=S.p; x=S.x(:)'; y=S.y(:)';
assert(abs(p.kappa-.0004)<1e-12 && p.L==5 && p.alpha_t==1 && abs(p.delta-.04)<1e-12);
[d,k]=min(abs(S.times)); assert(d<1e-12); E=double(S.result.snapshots{k});
[X,Y]=meshgrid(x,y); e=.5*(1+tanh((p.radius0-hypot(X,Y))/p.delta)); q=.5*(1-tanh(X/p.delta));
assert(isequal(size(E),[numel(y),numel(x),3]));
assert(max(abs(E-cat(3,e,q.*(1-e),(1-q).*(1-e))),[],'all')<1e-10);
[~,lab]=max(E,[],3); area=nnz(lab==1)*p.dx*p.dy;
assert(abs(area-.2835)<1e-10); partition=max(abs(sum(E,3)-1),[],'all');
% Editable styling settings
font='Times New Roman'; fs=20; lw=1.6; dpi=600;
if ~any(strcmpi(listfonts,font)), font='Liberation Serif'; end
phaseColors=[232 182 107;144 184 211;168 205 166]/255;
lineColors=[182 106 22;39 107 155;54 124 61]/255;
f=figure('Color','w','Units','pixels','Position',[30 30 2000 760],'Name','Fig01');
% Explicit axes positions keep all three data panels square and leave legend space.
pos=[110 180 470 470; 710 180 470 470; 1450 180 470 470]./[2000 760 2000 760];
a=gobjects(1,3); for i=1:3
 a(i)=axes(f,'Position',pos(i,:),'FontName',font,'FontSize',fs,'FontWeight','bold','LineWidth',lw,'Box','on','TickDir','out','Layer','top'); hold(a(i),'on');
end
imagesc(a(1),x,y,lab); colormap(a(1),phaseColors); clim(a(1),[.5 3.5]);
% Separate phase label and radius dimension vertically; radius remains at y=0.
text(a(1),0,.12,'\eta_1','Interpreter','tex','FontSize',25,'FontWeight','bold','HorizontalAlignment','center');
text(a(1),-.64,.73,'\eta_2','Interpreter','tex','FontSize',25,'FontWeight','bold','HorizontalAlignment','center');
text(a(1),.64,.73,'\eta_3','Interpreter','tex','FontSize',25,'FontWeight','bold','HorizontalAlignment','center');
r=p.radius0; j=r+p.delta*atanh(1/3);
plot(a(1),[0 0],[-j j],'ko','MarkerFaceColor','k','MarkerSize',5,'LineStyle','none');
% Data-coordinate arrows (editable line objects), not figure-normalized annotations.
arrow(a(1),[.55 .40],[0 j],.045); arrow(a(1),[.55 -.40],[0 -j],.045);
text(a(1),.60,.40,'TJ','FontName',font,'FontSize',fs,'FontWeight','bold'); text(a(1),.60,-.40,'TJ','FontName',font,'FontSize',fs,'FontWeight','bold');
arrow(a(1),[0 0],[r 0],.035); arrow(a(1),[r 0],[0 0],.035);
text(a(1),r/2,-.13,'R_0','Interpreter','tex','FontSize',22,'FontWeight','bold','HorizontalAlignment','center');
imagesc(a(2),x,y,E(:,:,1)); clim(a(2),[0 1]);
% Use built-in parula rather than requiring an external viridis package.
colormap(a(2),parula(256));
contour(a(2),x,y,E(:,:,1),[.1 .1],'w--','LineWidth',.9);
contour(a(2),x,y,E(:,:,1),[.9 .9],'w-','LineWidth',.9);
% Independent colour-scale axes: never let MATLAB choose the tick side.
% Match panel (b) exactly, with a separate white gutter for labels.
cax=axes(f,'Units','normalized','Position',[1210 220 24 390]./[2000 760 2000 760]);
cv=linspace(0,1,256)';
imagesc(cax,[0 1],cv,repmat(cv,1,2)); colormap(cax,parula(256)); clim(cax,[0 1]);
set(cax,'YDir','normal','XLim',[0 1],'YLim',[0 1], ...
 'XTick',[],'YTick',[0 .5 1],'YTickLabel',{'0','0.5','1'}, ...
 'YAxisLocation','right','FontName',font,'FontSize',fs,'FontWeight','bold', ...
 'XColor','k','YColor','k','TickDir','out','Box','on','LineWidth',1.2,'Layer','top');
% Horizontal colour-scale label above the scale, outside the field map.
text(cax,.5,1.09,'\eta_1','Units','normalized','Interpreter','tex', ...
 'FontName',font,'FontSize',fs+2,'FontWeight','bold','Color','k', ...
 'HorizontalAlignment','center','VerticalAlignment','bottom','Clipping','off');

for i=1:2
 axis(a(i),'xy'); axis(a(i),'image'); xlim(a(i),[-1 1]); ylim(a(i),[-1 1]); xticks(a(i),[-1 0 1]); yticks(a(i),[-1 0 1]);
 xlabel(a(i),'x','Interpreter','tex'); ylabel(a(i),'y','Interpreter','tex');
end
[dy,iy]=min(abs(y)); assert(dy<1e-12);
h=gobjects(1,3); for i=1:3, h(i)=plot(a(3),x,E(iy,:,i),'Color',lineColors(i,:),'LineWidth',3.0); end
xline(a(3),-r,':','Color',[.5 .5 .5],'HandleVisibility','off'); xline(a(3),r,':','Color',[.5 .5 .5],'HandleVisibility','off');
xlim(a(3),[-1 1]); ylim(a(3),[-.025 1.05]); xticks(a(3),-1:.5:1); yticks(a(3),0:.25:1); pbaspect(a(3),[1 1 1]);
xlabel(a(3),'x at y = 0','Interpreter','tex'); ylabel(a(3),'Order parameter');
lg=legend(a(3),h,{'\eta_1','\eta_2','\eta_3'},'Interpreter','tex','Orientation','horizontal','Box','off','FontSize',fs,'FontWeight','bold','FontName',font); lg.Units='normalized'; lg.Position=[1450 50 470 55]./[2000 760 2000 760];
for i=1:3
 a(i).Position=pos(i,:); a(i).XLabel.FontWeight='bold'; a(i).YLabel.FontWeight='bold'; a(i).XLabel.FontSize=fs+2; a(i).YLabel.FontSize=fs+2; text(a(i),-.085,1.065,sprintf('(%c)',char(96+i)),'Units','normalized','FontName',font,'FontSize',fs+2,'FontWeight','bold','Clipping','off');
end
drawnow; mkdir(out); base=fullfile(out,'Fig01_Physical_Configuration_v3');
savefig(f,[base '.fig']);
% Both exports use raster rendering to avoid inconsistent vector image layers.
% The editable FIG remains the source for later changes.
exportgraphics(f,[base '.png'],'Resolution',dpi,'BackgroundColor','white');
exportgraphics(f,[base '.pdf'],'ContentType','image','Resolution',dpi,'BackgroundColor','white');
fprintf('Initial area=%.8f | partition max=%.3e | source=%s\nOutput: %s\n',area,partition,ref,out);
end
function arrow(ax,start,finish,h)
 v=finish-start; u=v/norm(v); n=[-u(2) u(1)]; b=finish-h*u;
 plot(ax,[start(1) finish(1)],[start(2) finish(2)],'k-','LineWidth',1.6);
 plot(ax,[b(1)+.45*h*n(1) finish(1) b(1)-.45*h*n(1)],[b(2)+.45*h*n(2) finish(2) b(2)-.45*h*n(2)],'k-','LineWidth',1.6);
end
