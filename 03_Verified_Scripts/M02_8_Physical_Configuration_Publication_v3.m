function M02_8_Physical_Configuration_Publication_v3
% Figure 1: circular and elliptical initial fields, plotting only.
% Save in AC_PINN_2026_Verified_Work/03_Verified_Scripts.
work=fileparts(fileparts(mfilename('fullpath')));
A=fullfile(work,'04_Additional_Experiments');
paths={fullfile(A,'B07_3_Thin_Interface_FDM','20261204_080152_690','NAC_Extended.mat'), ...
       fullfile(A,'E01_Elliptical_Benchmark','20261206_130942_125','NAC_Ellipse_Reference.mat')};
out=fullfile(work,'10_Final_Manuscript','02_Figures','Main','M02_8_Physical_Configuration_v3',char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
% Read saved references, not regenerated fields.
for g=1:2
    assert(isfile(paths{g}),'Missing reference: %s',paths{g});
    S=load(paths{g},'p','x','y','times'); p=S.p;
    x{g}=double(S.x(:)'); y{g}=double(S.y(:)');
    [dt,k]=min(abs(S.times)); assert(dt<1e-12,'No t=0 snapshot');
    assert(abs(p.kappa-.0004)<1e-12 && p.L==5 && p.alpha_t==1 && abs(p.delta-.04)<1e-12);
    assert(p.A==1 && p.B==1 && abs(p.radius0-.3)<1e-12);
    assert(numel(x{g})==201 && numel(y{g})==201);
    [X,Y]=meshgrid(x{g},y{g}); r=p.radius0; delta=p.delta;
    if g==1
        B=load(paths{g},'result'); E{g}=double(B.result.snapshots{k});
        d=r-hypot(X,Y); aa(g)=r; bb(g)=r;
        tj(g)=r+delta*atanh(1/3);
    else
        B=load(paths{g},'refs'); assert(isfield(B,'refs'),'Missing refs in ellipse MAT');
        E{g}=initialSnapshot(B.refs,k,numel(S.times));
        assert(abs(p.a-.36)<1e-12 && abs(p.b-.25)<1e-12);
        aa(g)=p.a; bb(g)=p.b;
        d=r*(1-sqrt((X/p.a).^2+(Y/p.b).^2+1e-12));
        tj(g)=p.b*sqrt((1+delta/r*atanh(1/3))^2-1e-12);
    end
    u=.5*(1+tanh(d/delta)); q=.5*(1-tanh(X/delta));
    expected=cat(3,u,q.*(1-u),(1-q).*(1-u));
    assert(isequal(size(E{g}),size(expected)),'Unexpected initial field shape');
    mismatch(g)=max(abs(E{g}-expected),[],'all');
    assert(mismatch(g)<2e-7,'Initial field mismatch: %.3e',mismatch(g));
    partition(g)=max(abs(sum(E{g},3)-1),[],'all');
    assert(partition(g)<2e-7 && min(E{g},[],'all')>=-1e-10 && max(E{g},[],'all')<=1+1e-10);
    [~,lab{g}]=max(E{g},[],3); area(g)=nnz(lab{g}==1)*p.dx*p.dy;
    clear B S
end
assert(isequal(x{1},x{2}) && isequal(y{1},y{2}),'Reference grids differ');
assert(abs(area(1)-.2835)<1e-10 && abs(area(2)-.2833)<1e-10,'Unexpected initial grain area');
% Editable visual settings, based on C01_1_Physical_Configuration_v3.
font='Times New Roman'; if ~any(strcmpi(listfonts,font)), font='Liberation Serif'; end
fs=30;
labelFS=32;
phaseFS=36;
panelFS=32;
legendFS=32;
lw=2.0;
dpi=600;
phaseColors=[232 182 107;144 184 211;168 205 166]/255;
lineColors=[182 106 22;39 107 155;54 124 61]/255;
W=2180; H=1540; f=figure('Color','w','Units','pixels','Position',[30 30 W H],'Name','Fig01 Circular and elliptical');
% Explicit square panels and dedicated colour-scale gutters.
rowY=[915 235];
panelX=[205 815 1580];
side=500;
for g=1:2
    for c=1:3
        pos=[panelX(c) rowY(g) side side]./[W H W H];
        ax(g,c)=axes(f,'Position',pos,'FontName',font,'FontSize',fs,'FontWeight','bold','LineWidth',lw,'Box','on','TickDir','out','Layer','top'); hold(ax(g,c),'on');
    end
    a=ax(g,1);

    rgbGrain=ind2rgb(double(lab{g}),phaseColors);

    image(a,x{g},y{g},rgbGrain);
    if g==1, py=.13; else, py=.13; end
    text(a,0,py,'\eta_1','FontName',font,'FontSize',phaseFS,'FontWeight','bold','HorizontalAlignment','center');
    text(a,-.64,.55,'\eta_2','FontName',font,'FontSize',phaseFS,'FontWeight','bold','HorizontalAlignment','center');
    text(a,.64,.55,'\eta_3','FontName',font,'FontSize',phaseFS,'FontWeight','bold','HorizontalAlignment','center');
    plot(a,[0 0],[-tj(g) tj(g)],'ko','MarkerFaceColor','k','MarkerSize',9,'LineStyle','none');
    for s=[-1 1]
        arrow(a,[.57 s*.46],[0 s*tj(g)],.055);
        text(a,.62,s*.46,'TJ','FontName',font,'FontSize',fs,'FontWeight','bold');
    end
    if g==1
        doubleArrow(a,[0 0],[aa(g) 0],.035);
        text(a,aa(g)/2,-.16,'R_0','FontName',font,'FontSize',labelFS,'FontWeight','bold','HorizontalAlignment','center');
    else
        % Semiaxis arrows point to nominal ellipse, not diffuse dominance boundary.
        doubleArrow(a,[0 0],[aa(g) 0],.035);
        % Draw the vertical semiaxis dimension on the left of the centreline,
        % with extension lines to its nominal endpoints.
        bx=-.17;
        plot(a,[bx 0],[0 0],'k:','LineWidth',1.2);
        plot(a,[bx 0],[bb(g) bb(g)],'k:','LineWidth',1.2);
        doubleArrow(a,[bx 0],[bx bb(g)],.025);
        text(a,aa(g)/2,-.13,'a','FontName',font,'FontSize',labelFS,'FontWeight','bold','HorizontalAlignment','center');
        text(a,-.27,bb(g)/2,'b','FontName',font,'FontSize',labelFS,'FontWeight','bold','HorizontalAlignment','center');
    end
    a=ax(g,2);

    cmap=parula(256);

    scalarField=E{g}(:,:,1);

    colorIndex=1+round(255*max(0,min(1,scalarField)));

    rgbField=ind2rgb(colorIndex,cmap);

    image(a,x{g},y{g},rgbField);
    contour(a,x{g},y{g},E{g}(:,:,1),[.1 .1],'w--','LineWidth',2.2);
    contour(a,x{g},y{g},E{g}(:,:,1),[.9 .9],'w-','LineWidth',2.2);
    cb=axes(f,'Position',[1340 rowY(g)+40 32 420]./[W H W H]);
    cv=linspace(0,1,256)';

    rgbScale=ind2rgb( ...
        repmat((1:256)',1,2), ...
        parula(256));

    image(cb,[0 1],cv,rgbScale);
    set(cb,'YDir','normal','XLim',[0 1],'YLim',[0 1],'XTick',[],'YTick',[0 .5 1],'YTickLabel',{'0','0.5','1'},'YAxisLocation','right','FontName',font,'FontSize',fs,'FontWeight','bold','TickDir','out','Box','on','LineWidth',1.3,'Layer','top');
    text(cb,.5,1.10,'\eta_1','Units','normalized','FontName',font,'FontSize',labelFS,'FontWeight','bold','HorizontalAlignment','center','Clipping','off');
    for c=1:2
        a=ax(g,c); axis(a,'xy'); axis(a,'image'); xlim(a,[-1 1]); ylim(a,[-1 1]); xticks(a,[-1 0 1]); yticks(a,[-1 0 1]); xlabel(a,'x'); ylabel(a,'y');
    end
    a=ax(g,3); [dy,iy]=min(abs(y{g})); assert(dy<1e-12);
    h=gobjects(1,3); for i=1:3, h(i)=plot(a,x{g},E{g}(iy,:,i),'Color',lineColors(i,:),'LineWidth',4.2); end
    xline(a,-aa(g),':','Color',[.5 .5 .5],'HandleVisibility','off'); xline(a,aa(g),':','Color',[.5 .5 .5],'HandleVisibility','off');
    xlim(a,[-1 1]); ylim(a,[-.025 1.05]); xticks(a,-1:.5:1); yticks(a,[0 0.5 1]); pbaspect(a,[1 1 1]); xlabel(a,'x at y = 0'); ylabel(a,'Order parameter');
    if g==2
        lg=legend(a,h,{'\eta_1','\eta_2','\eta_3'},'Interpreter','tex','Orientation','horizontal','Box','off','FontSize',legendFS,'FontWeight','bold','FontName',font);
        delete(lg);

        lax=axes(f, ...
            'Position',[0.20 0.025 0.60 0.055], ...
            'XLim',[0 1], ...
            'YLim',[0 1], ...
            'Visible','off');

        hold(lax,'on');

        lx=[0.10 0.43 0.76];

        for j=1:3

            plot(lax,[lx(j) lx(j)+0.11],[.5 .5], ...
                'Color',lineColors(j,:), ...
                'LineWidth',4.2);

            text(lax,lx(j)+0.135,.5, ...
                sprintf('\\eta_%d',j), ...
                'Interpreter','tex', ...
                'FontName',font, ...
                'FontSize',legendFS, ...
                'FontWeight','bold', ...
                'VerticalAlignment','middle');

        end
    end
    for c=1:3
        a=ax(g,c); a.Position=[panelX(c) rowY(g) side side]./[W H W H];
        a.XLabel.FontSize=labelFS; a.YLabel.FontSize=labelFS; a.XLabel.FontWeight='bold'; a.YLabel.FontWeight='bold';
        if c==3
            panelY=0.85;
        else
            panelY=0.965;
        end

        text(a,0.035,panelY, ...
            sprintf('(%c)',char(96+(g-1)*3+c)), ...
            'Units','normalized', ...
            'FontName',font, ...
            'FontSize',panelFS, ...
            'FontWeight','bold', ...
            'Color','k', ...
            'BackgroundColor','w', ...
            'Margin',3, ...
            'HorizontalAlignment','left', ...
            'VerticalAlignment','top', ...
            'Clipping','on');
    end
    names={'Circular','Elliptical'};
    text(ax(g,1),-0.32,0.5,names{g},'Units','normalized','Rotation',90, ...
        'FontName',font,'FontSize',34,'FontWeight','bold', ...
        'HorizontalAlignment','center','VerticalAlignment','middle','Clipping','off');
end
drawnow; mkdir(out); base=fullfile(out,'Fig01_Physical_Configuration');
savefig(f,[base '.fig']);
% Preserve the full white canvas rather than exportgraphics tight cropping.
ppi=96; % fixed pixel-to-paper scaling for reproducible margins
set(f,'PaperUnits','inches','PaperPositionMode','manual', ...
    'PaperPosition',[0 0 W/ppi H/ppi],'PaperSize',[W/ppi H/ppi], ...
    'InvertHardcopy','off');
print(f,[base '.png'],'-dpng',sprintf('-r%d',dpi),'-opengl');
print(f,[base '.pdf'],'-dpdf','-opengl',sprintf('-r%d',dpi));

    exportgraphics(f,[base '_Raster600.pdf'], ...
        'ContentType','image', ...
        'Resolution',600, ...
        'BackgroundColor','white');
[im,cm]=imread([base '.png']); if ~isempty(cm), im=im2uint8(ind2rgb(im,cm)); end
imwrite(im,[base '.tiff'],'Compression','lzw','Resolution',dpi);
T=table(["Circular";"Elliptical"],string(paths(:)),area(:),partition(:),mismatch(:),tj(:),'VariableNames',{'Geometry','SourcePath','InitialArea','PartitionMax','AnalyticICMaxDiff','AnalyticTJAbsY'});
writetable(T,fullfile(out,'Initial_Field_Verification.csv')); disp(T);
fprintf('FIG01 EXPORT COMPLETE\nOutput: %s\n',out);
end
function E=initialSnapshot(R,k,nt)
% Accept known reference container layouts, never substitute analytic fields.
if isstruct(R) && isscalar(R) && isfield(R,'snapshots'), R=R.snapshots; end
if iscell(R), E=double(R{k});
elseif isnumeric(R) && ndims(R)==4 && size(R,4)==nt, E=double(R(:,:,:,k));
elseif isnumeric(R) && ndims(R)==3 && nt==1, E=double(R);
else, error('Unrecognized ellipse refs layout: %s %s',class(R),mat2str(size(R))); end
end
function doubleArrow(ax,a,b,h)
arrow(ax,a,b,h); arrow(ax,b,a,h);
end
function arrow(ax,start,finish,h)
v=finish-start; u=v/norm(v); n=[-u(2) u(1)]; b=finish-h*u;
plot(ax,[start(1) finish(1)],[start(2) finish(2)],'k-','LineWidth',2.4);
plot(ax,[b(1)+.45*h*n(1) finish(1) b(1)-.45*h*n(1)],[b(2)+.45*h*n(2) finish(2) b(2)-.45*h*n(2)],'k-','LineWidth',2.4);
end
