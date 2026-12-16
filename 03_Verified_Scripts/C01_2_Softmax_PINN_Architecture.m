%% C01.2 | Editable schematic of the verified hard-constrained NAC PINN.
% No training or reference data required; architecture from B08_2f source.
% All coordinates below are normalized to the figure canvas.
work=fileparts(fileparts(mfilename('fullpath')));
out=fullfile(work,'06_Figures','C01_2_Softmax_PINN_Architecture',datestr(now,'yyyymmdd_HHMMSS_FFF'));
assert(~isfolder(out)); mkdir(out);
f=figure('Color','w','Units','pixels','Position',[40 40 1800 1000],'Renderer','painters');
a=axes(f,'Position',[0 0 1 1],'XLim',[0 1],'YLim',[0 1],'Visible','off'); hold(a,'on');
font='Times New Roman'; fs=20; ink=[.12 .18 .25]; blue=[.91 .95 .99]; green=[.90 .96 .91]; gold=[1 .96 .87]; grey=[.96 .96 .96];
% Top row: actual layer sizes, schematic repeated hidden layers.
box(a,[.025 .68 .115 .22],blue); txt(a,.0825,.855,'Input',fs+2,font); txt(a,.0825,.79,'x, y, \tau',fs+3,font); txt(a,.0825,.725,'\tau = t/T',fs,font);
box(a,[.175 .68 .315 .22],blue); txt(a,.3325,.862,'9 hidden layers',fs+2,font);
for xx=[.205 .275 .405 .465]
 for yy=[.755 .79 .825], plot(a,xx,yy,'o','MarkerSize',9,'MarkerFaceColor',[.25 .48 .68],'MarkerEdgeColor',ink); end
end
for j=1:3, for k=1:3
 yy=[.755 .79 .825]; plot(a,[.205 .275],[yy(j) yy(k)],'-','Color',[.65 .73 .8],'LineWidth',.7); plot(a,[.405 .465],[yy(j) yy(k)],'-','Color',[.65 .73 .8],'LineWidth',.7);
end,end
txt(a,.34,.79,'\cdots',fs+4,font); txt(a,.3325,.713,'40 neurons/layer; Swish',fs,font);
box(a,[.525 .68 .115 .22],grey); txt(a,.5825,.85,'Linear',fs+2,font); txt(a,.5825,.79,'z_1, z_2, z_3',fs,font); txt(a,.5825,.73,'3 logits',fs,font);
box(a,[.675 .68 .15 .22],green); txt(a,.75,.85,'Softmax',fs+2,font); txt(a,.75,.78,'\eta_i = e^{z_i}/\Sigma_j e^{z_j}',fs,font); txt(a,.75,.725,'i = 1, 2, 3',fs,font);
box(a,[.86 .68 .115 .22],green); txt(a,.9175,.85,'Output',fs+2,font); txt(a,.9175,.79,'\eta_1, \eta_2, \eta_3',fs,font); txt(a,.9175,.73,'\Sigma_i \eta_i = 1',fs,font);
for v=[.14 .175;.49 .525;.64 .675;.825 .86]', arr(a,[v(1) .79],[v(2) .79],ink); end
% Branches: predictions and automatic differentiation, not FDM supervision.
plot(a,[.9175 .9175 .18 .18],[.68 .625 .625 .56],'-','Color',ink,'LineWidth',1.8); arr(a,[.18 .60],[.18 .56],ink);
plot(a,[.5 .5],[.625 .56],'-','Color',ink,'LineWidth',1.8); arr(a,[.5 .60],[.5 .56],ink);
arr(a,[.82 .625],[.82 .56],ink);
box(a,[.025 .29 .31 .27],gold); txt(a,.18,.52,'PDE collocation',fs+2,font); txt(a,.18,.468,'Automatic differentiation',fs,font); txt(a,.18,.415,'R_i = T^{-1}\eta_{i,\tau} - G_i + \eta_i\Sigma_j G_j',fs,font); txt(a,.18,.36,'G_i = L(Q_i + \kappa\nabla^2\eta_i)',fs,font); txt(a,.18,.315,'L_{PDE} = mean(R_i^2)',fs,font);
box(a,[.355 .29 .29 .27],gold); txt(a,.50,.52,'Initial condition',fs+2,font); txt(a,.50,.455,'t = 0',fs,font); txt(a,.50,.39,'Analytical initial field',fs,font); txt(a,.50,.325,'L_{IC} = mean[(\eta_i - \eta_i^0)^2]',fs,font);
box(a,[.665 .29 .31 .27],gold); txt(a,.82,.52,'Neumann boundary',fs+2,font); txt(a,.82,.455,'Automatic differentiation',fs,font); txt(a,.82,.39,'\nabla\eta_i \cdot n = 0',fs,font); txt(a,.82,.325,'L_{BC} = mean[(\nabla\eta_i \cdot n)^2]',fs,font);
% Common loss and optimizer. Current formulation alpha_t = 1.
for xx=[.18 .5 .82], plot(a,[xx xx],[.29 .245],'-','Color',ink,'LineWidth',1.8); end
plot(a,[.18 .82],[.245 .245],'-','Color',ink,'LineWidth',1.8); arr(a,[.5 .245],[.5 .213],ink);
box(a,[.26 .125 .48 .088],grey); txt(a,.5,.169,'L = L_{PDE} + 100 L_{IC} + 10 L_{BC}',fs+3,font);
arr(a,[.5 .125],[.5 .095],ink); box(a,[.36 .025 .28 .07],blue); txt(a,.5,.06,'Adam: update network weights',fs,font);
% Feedback arrow routed around outer left margin, avoiding labels.
plot(a,[.36 .012 .012 .3325 .3325],[.06 .06 .955 .955 .90],'--','Color',ink,'LineWidth',1.6); arr(a,[.3325 .94],[.3325 .90],ink);
drawnow; base=fullfile(out,'Fig02_Softmax_PINN_Architecture'); savefig(f,[base '.fig']);
exportgraphics(f,[base '.png'],'Resolution',600,'BackgroundColor','white');
exportgraphics(f,[base '.pdf'],'ContentType','vector','BackgroundColor','white');
fprintf('C01.2 schematic | 3 inputs, 9 x 40 Swish, 3 logits, Softmax\nOutput: %s\n',out);
function box(a,r,c)
 rectangle(a,'Position',r,'FaceColor',c,'EdgeColor',[.18 .25 .32],'LineWidth',1.6,'Curvature',.04);
end
function txt(a,x,y,s,fs,font)
 text(a,x,y,s,'Interpreter','tex','FontName',font,'FontSize',fs,'FontWeight','bold','HorizontalAlignment','center','VerticalAlignment','middle','Color',[.12 .18 .25]);
end
function arr(a,p,q,c)
 v=q-p; u=v/norm(v); n=[-u(2) u(1)]; h=.009; b=q-h*u; plot(a,[p(1) q(1)],[p(2) q(2)],'-','Color',c,'LineWidth',1.7); patch(a,[q(1) b(1)+.45*h*n(1) b(1)-.45*h*n(1)],[q(2) b(2)+.45*h*n(2) b(2)-.45*h*n(2)],c,'EdgeColor','none');
end
