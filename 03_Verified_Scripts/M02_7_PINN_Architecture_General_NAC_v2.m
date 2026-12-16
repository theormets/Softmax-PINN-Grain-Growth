
clear;
clc;
close all;

%% M02.7 - General isotropic and anisotropic NAC PINN
% Editable publication-quality vector schematic.
% No training or numerical reference data required.

WORK = fileparts(fileparts(mfilename('fullpath')));

runID = char(datetime('now', ...
    'Format','yyyyMMdd_HHmmss_SSS'));

OUT = fullfile(WORK,'10_Final_Manuscript', ...
    '02_Figures','Main', ...
    'M02_7_PINN_Architecture_v2',runID);

mkdir(OUT);

fprintf('\n===== M02.7 GENERAL NAC PINN ARCHITECTURE =====\n');

%% 1. Figure configuration

FONT = 'Times New Roman';

ink    = [0.10 0.13 0.18];
blue   = [0.89 0.94 0.99];
purple = [0.95 0.90 0.98];
green  = [0.91 0.96 0.88];
gold   = [1.00 0.96 0.85];
orange = [1.00 0.92 0.84];
rose   = [0.99 0.91 0.92];
grey   = [0.96 0.96 0.96];

f = figure( ...
    'Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 38 26], ...
    'Renderer','painters');

ax = axes(f, ...
    'Position',[0.025 0.025 0.95 0.95], ...
    'XLim',[0 1], ...
    'YLim',[0 1], ...
    'Visible','off');

hold(ax,'on');

FS_TITLE = 17;
FS_TEXT  = 15;
FS_MATH  = 17;

%% 2. Input coordinates

box(ax,[0.030 0.735 0.100 0.195],blue);

txt(ax,0.080,0.905,'Inputs',FS_TITLE,FONT);

mathtext(ax,0.080,0.856,'$x$',FS_MATH);
mathtext(ax,0.080,0.813,'$y$',FS_MATH);
mathtext(ax,0.080,0.770,'$\tau=t/T$',FS_MATH);

%% 3. Fully connected neural network

box(ax,[0.155 0.735 0.350 0.195],purple);

txt(ax,0.330,0.905, ...
    'Fully connected PINN',FS_TITLE,FONT);

layerX = [0.190 0.265 0.395 0.470];
nodeY = [0.795 0.825 0.855];

% Connections drawn before neurons
for k = [1 3]
    for j = 1:numel(nodeY)
        for m = 1:numel(nodeY)

            plot(ax, ...
                [layerX(k),layerX(k+1)], ...
                [nodeY(j),nodeY(m)], ...
                '-', ...
                'Color',[0.40 0.40 0.45], ...
                'LineWidth',0.85);

        end
    end
end

for k = 1:numel(layerX)

    for j = 1:numel(nodeY)

        plot(ax,layerX(k),nodeY(j),'o', ...
            'MarkerSize',13, ...
            'MarkerFaceColor',[0.79 0.61 0.87], ...
            'MarkerEdgeColor',ink, ...
            'LineWidth',1.2);

    end

end

mathtext(ax,layerX(1),0.875,'$h^{(1)}$',15);
mathtext(ax,layerX(2),0.875,'$h^{(2)}$',15);
mathtext(ax,layerX(3),0.875,'$h^{(8)}$',15);
mathtext(ax,layerX(4),0.875,'$h^{(9)}$',15);

mathtext(ax,0.330,0.825,'$\cdots$',24);

txt(ax,0.330,0.760, ...
    '9 hidden layers × 40 neurons (Swish)', ...
    FS_TEXT,FONT);

%% 4. Linear logits

box(ax,[0.530 0.735 0.090 0.195],purple);

txt(ax,0.575,0.910,'Linear',FS_TITLE,FONT);
txt(ax,0.575,0.884,'logits',FS_TITLE,FONT);

mathtext(ax,0.575,0.844,'$a_1$',FS_MATH);
mathtext(ax,0.575,0.807,'$a_2$',FS_MATH);
mathtext(ax,0.575,0.770,'$a_3$',FS_MATH);

%% 5. Softmax transformation

box(ax,[0.645 0.735 0.155 0.195],gold);

txt(ax,0.7225,0.905,'Softmax',FS_TITLE,FONT);

mathtext(ax,0.7225,0.835, ...
    '$\widehat{\eta}_i=\frac{e^{a_i}}{\sum_{j=1}^{3}e^{a_j}}$', ...
    19);

mathtext(ax,0.7225,0.770,'$i=1,2,3$',FS_TEXT);

%% 6. Predicted fields

box(ax,[0.825 0.735 0.145 0.195],green);

txt(ax,0.8975,0.905,'Predicted fields',FS_TITLE,FONT);

mathtext(ax,0.8975,0.855, ...
    '$\widehat{\eta}_1,\widehat{\eta}_2,\widehat{\eta}_3$', ...
    FS_MATH);

mathtext(ax,0.8975,0.812, ...
    '$\sum_{i=1}^{3}\widehat{\eta}_i=1$', ...
    FS_MATH);

mathtext(ax,0.8975,0.770, ...
    '$0\leq\widehat{\eta}_i\leq1$', ...
    FS_MATH);

%% 7. Top-row arrows

pairs = [
    0.130 0.155
    0.505 0.530
    0.620 0.645
    0.800 0.825
];

for k = 1:size(pairs,1)

    arr(ax, ...
        [pairs(k,1),0.830], ...
        [pairs(k,2),0.830],ink);

end

%% 8. Automatic differentiation and physical branches

plot(ax,[0.8975 0.8975], ...
    [0.735 0.695], ...
    '-','Color',ink,'LineWidth',1.7);

plot(ax,[0.205 0.8975], ...
    [0.695 0.695], ...
    '-','Color',ink,'LineWidth',1.7);

txt(ax,0.500,0.715, ...
    'Physics-informed residual and constraint evaluation', ...
    FS_TEXT,FONT);

arr(ax,[0.205 0.695],[0.205 0.655],ink);
arr(ax,[0.515 0.695],[0.515 0.655],ink);
arr(ax,[0.820 0.695],[0.820 0.655],ink);

%% 9. Governing equation

box(ax,[0.030 0.280 0.350 0.375],purple);

txt(ax,0.205,0.630, ...
    'Governing equation (NAC)', ...
    FS_TITLE,FONT);

mathtext(ax,0.205,0.583, ...
    ['$\mathcal{R}_i=T^{-1}\partial_\tau\widehat{\eta}_i' ...
    '-\widehat{G}_i+\widehat{\eta}_i' ...
    '\sum_{j=1}^{3}\widehat{G}_j$'], ...
    17);

mathtext(ax,0.205,0.534, ...
    ['$\widehat{G}_i=\frac{L}{\alpha_t}' ...
    '(Q_i(\widehat{\eta})+\nabla\cdot\widehat{\mathbf{J}}_i)$'], ...
    17);

txt(ax,0.205,0.484, ...
    'Isotropic flux',FS_TEXT,FONT);

mathtext(ax,0.205,0.448, ...
    '$\widehat{\mathbf{J}}_i=\kappa_0\nabla\widehat{\eta}_i$', ...
    17);

txt(ax,0.205,0.410, ...
    'Anisotropic flux',FS_TEXT,FONT);

mathtext(ax,0.205,0.374, ...
    ['$\widehat{\mathbf{J}}_i=' ...
    '\partial f_{\mathrm{grad},i}/\partial\widehat{\mathbf{p}}_i$'], ...
    16);

mathtext(ax,0.205,0.337, ...
    '$N_f=4096$',FS_MATH);

mathtext(ax,0.205,0.303, ...
    '$\mathcal{L}_{\mathrm{PDE}}=\mathrm{mean}(\mathcal{R}_i^2)$', ...
    17);

%% 10. Initial condition

box(ax,[0.400 0.280 0.230 0.375],green);

txt(ax,0.515,0.630, ...
    'Initial condition',FS_TITLE,FONT);

txt(ax,0.515,0.570, ...
    'Analytical initial-condition target', ...
    FS_TEXT,FONT);

mathtext(ax,0.515,0.515, ...
    '$\widehat{\eta}_i(x,y,0)=\eta_i^0(x,y)$', ...
    17);

txt(ax,0.515,0.450, ...
    'Initial-condition points', ...
    FS_TEXT,FONT);

mathtext(ax,0.515,0.410, ...
    '$N_0=4096$',FS_MATH);

mathtext(ax,0.515,0.315, ...
    ['$\mathcal{L}_{\mathrm{IC}}=' ...
    '\mathrm{mean}[(\widehat{\eta}_i-\eta_i^0)^2]$'], ...
    17);

%% 11. Boundary condition

box(ax,[0.650 0.280 0.320 0.375],orange);

txt(ax,0.810,0.630, ...
    'Boundary condition',FS_TITLE,FONT);

txt(ax,0.810,0.590, ...
    'Natural zero-flux target',FS_TEXT,FONT);

mathtext(ax,0.810,0.538, ...
    '$\widehat{\mathbf{J}}_i\cdot\mathbf{n}=0$', ...
    18);

mathtext(ax,0.810,0.485, ...
    ['$\mathcal{B}_i=' ...
    '\frac{\widehat{\mathbf{J}}_i\cdot\mathbf{n}}{\kappa_0}$'], ...
    19);

txt(ax,0.810,0.425, ...
    'Boundary collocation points', ...
    FS_TEXT,FONT);

mathtext(ax,0.810,0.385, ...
    '$N_b=512$',FS_MATH);

mathtext(ax,0.810,0.315, ...
    '$\mathcal{L}_{\mathrm{BC}}=\mathrm{mean}(\mathcal{B}_i^2)$', ...
    17);

%% 12. Combined objective

for xx = [0.205 0.515 0.810]

    plot(ax,[xx xx],[0.280 0.255], ...
        '-','Color',ink,'LineWidth',1.7);

end

plot(ax,[0.205 0.810],[0.255 0.255], ...
    '-','Color',ink,'LineWidth',1.7);

arr(ax,[0.515 0.255],[0.515 0.235],ink);

box(ax,[0.240 0.150 0.550 0.085],blue);

txt(ax,0.515,0.215, ...
    'Total physics-informed loss',FS_TITLE,FONT);

mathtext(ax,0.515,0.174, ...
    ['$\mathcal{L}=\mathcal{L}_{\mathrm{PDE}}' ...
    '+100\mathcal{L}_{\mathrm{IC}}' ...
    '+10\mathcal{L}_{\mathrm{BC}}$'], ...
    20);

%% 13. Optimizer

arr(ax,[0.515 0.150],[0.515 0.115],ink);

box(ax,[0.390 0.045 0.250 0.070],purple);

txt(ax,0.515,0.080, ...
    'Optimizer: Adam',FS_TITLE,FONT);

%% 14. Network parameter update

box(ax,[0.030 0.035 0.300 0.090],grey);

txt(ax,0.180,0.095, ...
    'Update network parameters', ...
    FS_TITLE,FONT);

txt(ax,0.180,0.058, ...
    'All trainable weights and biases', ...
    FS_TEXT,FONT);

arr(ax,[0.390 0.080],[0.330 0.080],ink);

% Feedback arrow

plot(ax, ...
    [0.030 0.012 0.012 0.330 0.330], ...
    [0.080 0.080 0.970 0.970 0.945], ...
    '--', ...
    'Color',[0.40 0.12 0.55], ...
    'LineWidth',1.8);

arr(ax,[0.330 0.945], ...
    [0.330 0.930], ...
    [0.40 0.12 0.55]);

%% 15. Scope annotation

txt(ax,0.820,0.085, ...
    'Isotropic and anisotropic NAC', ...
    FS_TEXT,FONT);

txt(ax,0.820,0.055, ...
    'No FDM supervision during training', ...
    FS_TEXT-1,FONT);

%% 16. Export publication files

plot(ax,[0 1 1 0 0],[0 0 1 1 0], ...
    'Color',[1 1 1], ...
    'LineWidth',0.1);


drawnow;

BASEFIG = fullfile(OUT, ...
    'Fig02_Softmax_PINN_Architecture');

savefig(f,[BASEFIG '.fig']);

exportgraphics(f,[BASEFIG '.pdf'], ...
    'ContentType','vector', ...
    'BackgroundColor','white');

exportgraphics(f,[BASEFIG '.png'], ...
    'Resolution',600, ...
    'BackgroundColor','white');

exportgraphics(f,[BASEFIG '.tiff'], ...
    'Resolution',600, ...
    'BackgroundColor','white');

%% 17. Verification report

fid = fopen(fullfile(OUT, ...
    'Figure_Verification.txt'),'w');

assert(fid>0);

fprintf(fid,'General NAC PINN architecture - Version 2\n');
fprintf(fid,'Inputs: x, y, tau=t/T\n');
fprintf(fid,'Hidden layers: 9\n');
fprintf(fid,'Neurons per layer: 40\n');
fprintf(fid,'Activation: Swish\n');
fprintf(fid,'Output logits: 3\n');
fprintf(fid,'Output activation: Softmax\n');
fprintf(fid,'Trainable parameters: 13403\n');
fprintf(fid,'PDE/IC/BC weights: 1/100/10\n');
fprintf(fid,'Isotropic and anisotropic fluxes included\n');
fprintf(fid,'Natural zero-flux boundary included\n');
fprintf(fid,'Normalized boundary residual included\n');
fprintf(fid,'Interior collocation points: 4096\n');
fprintf(fid,'Initial-condition points: 4096\n');
fprintf(fid,'Boundary-condition points: 512\n');
fprintf(fid,'Improved equation and box spacing\n');
fprintf(fid,'Original source files preserved\n');

fclose(fid);

fprintf('\nOutput directory:\n%s\n',OUT);

fprintf('\n===== M02.7 COMPLETED SUCCESSFULLY =====\n');

%% Local functions

function box(ax,r,c)

    rectangle(ax, ...
        'Position',r, ...
        'FaceColor',c, ...
        'EdgeColor',[0.20 0.24 0.30], ...
        'LineWidth',1.5, ...
        'Curvature',0.035);

end

function txt(ax,x,y,s,fs,font)

    text(ax,x,y,s, ...
        'Interpreter','none', ...
        'FontName',font, ...
        'FontSize',fs, ...
        'FontWeight','bold', ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','middle', ...
        'Color',[0.10 0.13 0.18]);

end

function mathtext(ax,x,y,s,fs)

    text(ax,x,y,s, ...
        'Interpreter','latex', ...
        'FontSize',fs, ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','middle', ...
        'Color',[0.10 0.13 0.18]);

end

function arr(ax,p,q,c)

    v = q-p;
    u = v/norm(v);
    n = [-u(2) u(1)];

    h = 0.009;
    b = q-h*u;

    plot(ax,[p(1) q(1)],[p(2) q(2)], ...
        '-','Color',c,'LineWidth',1.7);

    patch(ax, ...
        [q(1),b(1)+0.40*h*n(1),b(1)-0.40*h*n(1)], ...
        [q(2),b(2)+0.40*h*n(2),b(2)-0.40*h*n(2)], ...
        c,'EdgeColor','none');

end

