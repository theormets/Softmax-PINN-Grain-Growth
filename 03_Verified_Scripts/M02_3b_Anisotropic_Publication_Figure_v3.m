
clear;
clc;
close all;

%% M02.3b - Anisotropic three-grain evolution

WORK = '/data/SG/matlab_results/PFM_matlab/NN/GPU_based/3_phase/Uniform_vs_biased_coll/publish_code/AC_PINN_2026_Verified_Work';

SRC = fullfile(WORK, ...
    '04_Additional_Experiments', ...
    'E03_Anisotropic_GB', ...
    'E03_3_20261211_154718_478');

FILE = fullfile(SRC,'E03_3_Evolution.fig');

runID = char(datetime('now', ...
    'Format','yyyyMMdd_HHmmss_SSS'));

OUT = fullfile(WORK,'10_Final_Manuscript', ...
    '02_Figures','Main', ...
    'M02_3_Anisotropic_Evolution_v3',runID);

mkdir(OUT);

fprintf('\n===== M02.3b ANISOTROPIC PUBLICATION FIGURE =====\n');

%% 1. Load verified source

assert(isfile(FILE));

oldFig = openfig(FILE,'invisible');

oldAxes = findall(oldFig,'Type','axes');
oldAxes = flipud(oldAxes(:));

assert(numel(oldAxes)==12);

epsValues = [0 0.02 0.04];

times = [0 3 5];

for k = 1:9

    row = ceil(k/3);
    col = mod(k-1,3)+1;

    expectedTitle = sprintf( ...
        'epsilon=%.2f, t=%d', ...
        epsValues(row),times(col));

    assert(strcmp(string(oldAxes(k).Title.String), ...
        string(expectedTitle)), ...
        'Unexpected source axis order.');

end

%% 2. Publication configuration

FONT = 'Arial';

colors = [
    0.0000 0.4470 0.7410
    0.8500 0.3250 0.0980
    0.1800 0.5800 0.3000
];

markers = {'o','s','^'};

panels = arrayfun(@(k)sprintf('(%c)', ...
    char(96+k)),1:12, ...
    'UniformOutput',false);

fig = figure('Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 29 32], ...
    'Visible','off');

axs = gobjects(12,1);

imageChecks = 0;
curveChecks = 0;

%% 3. Microstructure montage

% Square panels with compact, controlled spacing.

imgWidth = 0.205;
imgHeight = imgWidth*29/32;

imgLefts = [0.170 0.4075 0.645];

imgBottoms = [0.755 0.535 0.315];

for k = 1:9

    row = ceil(k/3);
    col = mod(k-1,3)+1;

    oa = oldAxes(k);

    ax = copyobj(oa,fig);

    axs(k) = ax;

    ax.Units = 'normalized';

    ax.Position = [imgLefts(col), ...
        imgBottoms(row), ...
        imgWidth,imgHeight];

    %% Preserve original image data

    oldImage = findall(oa,'Type','image');
    newImage = findall(ax,'Type','image');

    assert(numel(oldImage)==1);
    assert(numel(newImage)==1);

    assert(isequaln(oldImage.CData, ...
        newImage.CData));

    assert(isequaln(oldImage.XData, ...
        newImage.XData));

    assert(isequaln(oldImage.YData, ...
        newImage.YData));

    assert(isequaln(oldImage.CDataMapping, ...
        newImage.CDataMapping));

    colormap(ax,colormap(oa));

    ax.CLim = oa.CLim;

    assert(isequaln(colormap(ax),colormap(oa)));

    imageChecks = imageChecks+1;

    % Convert indexed colours to true RGB for
    % reliable PDF rendering.

    C = oldImage.CData;
    cmap = colormap(oa);

    if ismatrix(C)

        nColors = size(cmap,1);

        if strcmp(oldImage.CDataMapping,'direct')

            if isinteger(C) || islogical(C)
                idx = double(C)+1;
            else
                idx = fix(double(C));
            end

        else

            limits = oa.CLim;

            idx = fix((double(C)-limits(1)) ...
                ./diff(limits)*nColors)+1;

        end

        idx = max(1,min(nColors,idx));

        rgb = reshape(cmap(idx(:),:), ...
            size(C,1),size(C,2),3);

        assert(size(rgb,3)==3);
        assert(all(isfinite(rgb(:))));

        newImage.CData = rgb;

        fprintf('Panel %d: RGB conversion completed.\n',k);

    end

    %% Axis formatting

    axis(ax,'equal');

    xlim(ax,[-0.5 0.5]);
    ylim(ax,[-0.5 0.5]);

    ax.YDir = oa.YDir;

    set(ax, ...
        'FontName',FONT, ...
        'FontSize',13, ...
        'LineWidth',0.9, ...
        'TickDir','out', ...
        'Box','on', ...
        'Layer','top');

    grid(ax,'off');

    xticks(ax,[-0.5 0 0.5]);
    yticks(ax,[-0.5 0 0.5]);

    title(ax,'');
    xlabel(ax,'');
    ylabel(ax,'');

    % Display spatial labels only on the outer edges

    if row < 3
        ax.XTickLabel = {};
    end

    if col > 1
        ax.YTickLabel = {};
    end

    if row == 3
        xlabel(ax,'x', ...
            'FontName',FONT, ...
            'FontSize',15);
    end

    if col == 1
        ylabel(ax,'y', ...
            'FontName',FONT, ...
            'FontSize',15);
    end

    % Panel labels inside upper-left corners

    text(ax,0.035,0.965,panels{k}, ...
        'Units','normalized', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','top', ...
        'FontName',FONT, ...
        'FontSize',16, ...
        'FontWeight','bold', ...
        'BackgroundColor','w', ...
        'Margin',2);

end

%% 4. Common time labels

for col = 1:3

    annotation(fig,'textbox', ...
        [imgLefts(col) 0.950 imgWidth 0.030], ...
        'String',sprintf('t = %d',times(col)), ...
        'FontName',FONT, ...
        'FontSize',17, ...
        'FontWeight','bold', ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','middle', ...
        'EdgeColor','none');

end


%% 5. Common vertical anisotropy labels

for row = 1:3

    ax = axs((row-1)*3+1);

    text(ax,-0.40,0.5, ...
        sprintf('\\epsilon = %.2f',epsValues(row)), ...
        'Units','normalized', ...
        'Interpreter','tex', ...
        'Rotation',90, ...
        'FontName',FONT, ...
        'FontSize',17, ...
        'FontWeight','bold', ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','middle', ...
        'Clipping','off');

end

%% 6. Physical diagnostic panels

plotLefts = [0.090 0.420 0.750];

plotWidth = 0.215;

plotBottom = 0.105;

plotHeight = 0.145;

% Map the unnamed source curves using their verified
% final values from M02.3a.

expectedFinal = [
     0.2435        0.2445        0.2467
    -0.00107192955 -0.00112213702 -0.00120608792
   118.274482     111.951597     106.447006
];

matchTolerance = [1e-10 1e-10 1e-4];

for k = 10:12

    col = k-9;

    oa = oldAxes(k);

    ax = copyobj(oa,fig);

    axs(k) = ax;

    ax.Units = 'normalized';

    ax.Position = [plotLefts(col), ...
        plotBottom,plotWidth,plotHeight];

    oldLines = findall(oa,'Type','line');
    newLines = findall(ax,'Type','line');

    assert(numel(oldLines)==3);
    assert(numel(newLines)==3);

    %% Verify and identify each curve

    for m = 1:3

        finalValue = expectedFinal(col,m);

        io = arrayfun(@(h) ...
            abs(h.YData(end)-finalValue) ...
            < matchTolerance(col),oldLines);

        in = arrayfun(@(h) ...
            abs(h.YData(end)-finalValue) ...
            < matchTolerance(col),newLines);

        assert(nnz(io)==1, ...
            'Source curve identification failed.');

        assert(nnz(in)==1, ...
            'Copied curve identification failed.');

        ho = oldLines(io);
        hn = newLines(in);

        assert(isequaln(ho.XData,hn.XData));
        assert(isequaln(ho.YData,hn.YData));

        curveChecks = curveChecks+1;

        hn.Color = colors(m,:);
        hn.LineWidth = 2.2;
        hn.Marker = markers{m};
        hn.MarkerSize = 7;
        hn.MarkerFaceColor = 'w';
        hn.MarkerEdgeColor = colors(m,:);

        hn.DisplayName = sprintf( ...
            '\\epsilon = %.2f',epsValues(m));

    end

    ax.DataAspectRatioMode = 'auto';
    ax.PlotBoxAspectRatioMode = 'auto';

    set(ax, ...
        'FontName',FONT, ...
        'FontSize',13, ...
        'LineWidth',1.0, ...
        'TickDir','out', ...
        'Box','on', ...
        'Layer','top');

    xlim(ax,[0 5]);

    xticks(ax,0:1:5);

    grid(ax,'on');

    ax.GridAlpha = 0.10;
    ax.XMinorGrid = 'off';
    ax.YMinorGrid = 'off';

    xlabel(ax,'Time', ...
        'FontName',FONT, ...
        'FontSize',15, ...
        'FontWeight','bold');

    title(ax,'');

    switch k

        case 10

            ylim(ax,[0.24 0.29]);
            yticks(ax,0.24:0.01:0.29);

            ylabel(ax,'Central grain area');

            px = 0.035;
            py = 0.08;
            va = 'bottom';

        case 11

            ylim(ax,[-0.0015 0.0001]);

            yticks(ax,-0.0015:0.0005:0);

            ax.YAxis.Exponent = -3;

            ylabel(ax,'Energy change');

            px = 0.035;
            py = 0.08;
            va = 'bottom';

        case 12

            ylim(ax,[100 150]);

            yticks(ax,100:10:150);

            ylabel(ax,'Upper TJ sector angle (°)');

            px = 0.035;
            py = 0.08;
            va = 'bottom';

    end

    ax.YLabel.FontName = FONT;
    ax.YLabel.FontSize = 15;
    ax.YLabel.FontWeight = 'bold';

    hold(ax,'on');

    text(ax,px,py,panels{k}, ...
        'Units','normalized', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment',va, ...
        'FontName',FONT, ...
        'FontSize',16, ...
        'FontWeight','bold');

end

%% 7. Remove copied legends

lgds = findall(fig,'Type','legend');

delete(lgds);

%% 8. Common legend

lax = axes('Parent',fig, ...
    'Units','normalized', ...
    'Position',[0.15 0.018 0.75 0.032], ...
    'XLim',[0 1], ...
    'YLim',[0 1], ...
    'Visible','off');

hold(lax,'on');

legendX = [0.02 0.35 0.68];

for m = 1:3

    x0 = legendX(m);

    plot(lax,[x0 x0+0.10],[0.5 0.5], ...
        'Color',colors(m,:), ...
        'LineWidth',2.2);

    plot(lax,x0+0.05,0.5,markers{m}, ...
        'MarkerSize',7, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',colors(m,:), ...
        'LineStyle','none');

    text(lax,x0+0.115,0.5, ...
        sprintf('\\epsilon = %.2f',epsValues(m)), ...
        'Interpreter','tex', ...
        'FontName',FONT, ...
        'FontSize',15, ...
        'VerticalAlignment','middle');

end

drawnow;

%% 9. Verification

assert(imageChecks==9);
assert(curveChecks==9);

fprintf('Image data checks: %d/9 PASS\n',imageChecks);
fprintf('Curve data checks: %d/9 PASS\n',curveChecks);

%% 10. Export

NAME = 'Fig_Anisotropic_Microstructure_Evolution';

exportgraphics(fig, ...
    fullfile(OUT,[NAME '.pdf']), ...
    'ContentType','vector', ...
    'BackgroundColor','white');

exportgraphics(fig, ...
    fullfile(OUT,[NAME '.png']), ...
    'Resolution',600, ...
    'BackgroundColor','white');

exportgraphics(fig, ...
    fullfile(OUT,[NAME '_Raster600.pdf']), ...
    'ContentType','image', ...
    'Resolution',600, ...
    'BackgroundColor','white');

savefig(fig,fullfile(OUT,[NAME '.fig']));

%% 11. Preserve numerical provenance

dataFiles = {
    'E03_3_Physical.csv'
    'E03_3_Kinetics.csv'
    'E03_3_Convergence.csv'
    'E03_3_Junctions.csv'
    'E03_3_FieldComparisons.csv'
    'E03_3_TJComparisons.csv'
};

for j = 1:numel(dataFiles)

    assert(isfile(fullfile(SRC,dataFiles{j})));

    copyfile(fullfile(SRC,dataFiles{j}), ...
        fullfile(OUT,dataFiles{j}));

end

fid = fopen(fullfile(OUT,'Verification.txt'),'w');

assert(fid>0);

fprintf(fid,'M02.3b Anisotropic evolution figure\n');
fprintf(fid,'Original source: %s\n',FILE);
fprintf(fid,'Image data checks: %d/9 PASS\n',imageChecks);
fprintf(fid,'Curve data checks: %d/9 PASS\n',curveChecks);
fprintf(fid,'Original image and curve data preserved.\n');
fprintf(fid,'Original colormaps preserved.\n');
fprintf(fid,'Indexed images converted to true RGB.\n');
fprintf(fid,'Vector and raster PDF exports created.\n');
fprintf(fid,'No additional simulations performed.\n');

fclose(fid);

close(oldFig);
close(fig);

fprintf('\nOutput directory:\n%s\n',OUT);

fprintf('\n===== M02.3b COMPLETED SUCCESSFULLY =====\n');

