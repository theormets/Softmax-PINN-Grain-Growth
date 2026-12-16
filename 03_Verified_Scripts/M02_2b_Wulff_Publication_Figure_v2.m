
clear;
clc;
close all;

%% M02.2b - Publication-quality Wulff validation

WORK = '/data/SG/matlab_results/PFM_matlab/NN/GPU_based/3_phase/Uniform_vs_biased_coll/publish_code/AC_PINN_2026_Verified_Work';

SRC = fullfile(WORK, ...
    '04_Additional_Experiments', ...
    'E03_Anisotropic_GB', ...
    'E03_2_20261211_144933_037');

FILE = fullfile(SRC,'E03_2_Wulff_FDM.fig');

runID = char(datetime('now', ...
    'Format','yyyyMMdd_HHmmss_SSS'));

OUT = fullfile(WORK,'10_Final_Manuscript', ...
    '02_Figures','Main', ...
    'M02_2_Wulff_Validation_v2',runID);

mkdir(OUT);

fprintf('\n===== M02.2b WULFF PUBLICATION FIGURE =====\n');

%% 1. Load original verified figure

assert(isfile(FILE),'Source figure not found.');

oldFig = openfig(FILE,'invisible');

oldAxes = findall(oldFig,'Type','axes');
oldAxes = flipud(oldAxes(:));

assert(numel(oldAxes)==6, ...
    'Unexpected number of source axes.');

for k = 1:3
    assert(contains(string(oldAxes(k).Title.String), ...
        "epsilon"),'Unexpected contour axis order.');
end

assert(contains(string(oldAxes(4).YLabel.String), ...
    "RMSE"),'Unexpected shape-error axis.');

assert(contains(string(oldAxes(5).YLabel.String), ...
    "Energy"),'Unexpected energy axis.');

assert(contains(string(oldAxes(6).YLabel.String), ...
    "area"),'Unexpected area axis.');

%% 2. Publication configuration

FONT = 'Arial';

colors = [
    0.0000 0.4470 0.7410
    0.8500 0.3250 0.0980
    0.1800 0.5800 0.3000
    0.4940 0.1840 0.5560
];

markers = {'o','s','^','d'};

styles = {'-','-','-','--'};

caseNames = {
    'Iso201'
    'Ani02_201'
    'Ani04_201'
    'Ani04_401'
};

caseLabels = {
    '\epsilon = 0, 201^2'
    '\epsilon = 0.02, 201^2'
    '\epsilon = 0.04, 201^2'
    '\epsilon = 0.04, 401^2'
};

panelLabels = {'(a)','(b)','(c)', ...
               '(d)','(e)','(f)'};

%% 3. Create new figure

fig = figure('Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 30 21], ...
    'Visible','off');

axs = gobjects(6,1);

lefts = [0.090 0.415 0.740];

rowBottoms = [0.590 0.155];

axWidth = 0.225;
axHeight = 0.315;

curveChecks = 0;
contourChecks = 0;

%% 4. Copy original verified graphics

for k = 1:6

    row = ceil(k/3);
    col = mod(k-1,3)+1;

    ax = copyobj(oldAxes(k),fig);

    axs(k) = ax;

    ax.Units = 'normalized';

    ax.Position = [lefts(col), ...
        rowBottoms(row),axWidth,axHeight];

    hold(ax,'on');

    set(ax, ...
        'FontName',FONT, ...
        'FontSize',11, ...
        'LineWidth',1.0, ...
        'TickDir','out', ...
        'Box','on', ...
        'Layer','top');

    ax.XLabel.FontName = FONT;
    ax.XLabel.FontSize = 13;
    ax.XLabel.FontWeight = 'bold';

    ax.YLabel.FontName = FONT;
    ax.YLabel.FontSize = 13;
    ax.YLabel.FontWeight = 'bold';

    ax.Title.FontName = FONT;
    ax.Title.FontSize = 14;
    ax.Title.FontWeight = 'bold';

    grid(ax,'on');

    ax.GridAlpha = 0.10;

    %% Top row: contours

    if k <= 3

        oldContour = findall(oldAxes(k), ...
            'Type','contour');

        newContour = findall(ax, ...
            'Type','contour');

        assert(numel(oldContour)==1);
        assert(numel(newContour)==1);

        assert(isequaln(oldContour.XData, ...
            newContour.XData));

        assert(isequaln(oldContour.YData, ...
            newContour.YData));

        assert(isequaln(oldContour.ZData, ...
            newContour.ZData));

        assert(isequaln(oldContour.LevelList, ...
            newContour.LevelList));

        contourChecks = contourChecks+1;

        newContour.LineColor = colors(1,:);
        newContour.LineWidth = 2.0;
        newContour.LineStyle = '-';

        hOld = findall(oldAxes(k),'Type','line');
        hNew = findall(ax,'Type','line');

        assert(numel(hOld)==1);
        assert(numel(hNew)==1);

        assert(isequaln(hOld.XData,hNew.XData));
        assert(isequaln(hOld.YData,hNew.YData));

        curveChecks = curveChecks+1;

        % Theoretical contour
        hNew.Color = [0.80 0.15 0.12];
        hNew.LineWidth = 1.8;
        hNew.LineStyle = '--';

        uistack(hNew,'top');

        axis(ax,'equal');

        xlim(ax,[-0.4 0.4]);
        ylim(ax,[-0.4 0.4]);

        xticks(ax,-0.4:0.2:0.4);
        yticks(ax,-0.4:0.2:0.4);

        xlabel(ax,'x');
        ylabel(ax,'y');

        epsValues = [0 0.02 0.04];

        title(ax,sprintf('\\epsilon = %.2f', ...
            epsValues(k)), ...
            'Interpreter','tex');

    %% Bottom row: numerical diagnostics

    else

        hOld = findall(oldAxes(k),'Type','line');
        hNew = findall(ax,'Type','line');

        assert(numel(hOld)==4);
        assert(numel(hNew)==4);

        for m = 1:4

            io = strcmp({hOld.DisplayName}, ...
                caseNames{m});

            in = strcmp({hNew.DisplayName}, ...
                caseNames{m});

            assert(nnz(io)==1);
            assert(nnz(in)==1);

            ho = hOld(io);
            hn = hNew(in);

            assert(isequaln(ho.XData,hn.XData));
            assert(isequaln(ho.YData,hn.YData));

            curveChecks = curveChecks+1;

            hn.Color = colors(m,:);
            hn.LineWidth = 1.9;
            hn.Marker = markers{m};
            hn.MarkerSize = 6;
            hn.MarkerFaceColor = 'w';
            hn.MarkerEdgeColor = colors(m,:);
            hn.LineStyle = styles{m};

        end

        xlabel(ax,'Time');

        xlim(ax,[0 20]);
        xticks(ax,0:5:20);

        title(ax,'');

        switch k

            case 4

                % Log scale reveals small shape errors
                for j = 1:numel(hNew)
                    assert(all(hNew(j).YData>0), ...
                        'Non-positive shape-error value.');
                end

                ax.YScale = 'log';
                ax.YMinorGrid = 'off';
                ax.XMinorGrid = 'off';

                ylim(ax,[1e-5 5e-2]);
                yticks(ax,[1e-5 1e-4 1e-3 1e-2]);

                ylabel(ax,'Radial RMSE / R_0');

            case 5

                ylim(ax,[-4.5e-5 0.3e-5]);

                yticks(ax,-4e-5:1e-5:0);

                ax.YAxis.Exponent = -5;

                ylabel(ax,'Energy change');

            case 6

                ylim(ax,[-0.3e-13 3.8e-13]);

                yticks(ax,0:1e-13:3e-13);

                ax.YAxis.Exponent = -13;

                ylabel(ax,'Relative diffuse-area change');

        end

    end

    % Panel label: avoid numerical curves

    px = 0.025;
    py = 0.965;
    ha = 'left';
    va = 'top';

    if k == 4
        px = 0.965;
        py = 0.965;
        ha = 'right';
    elseif k == 5
        px = 0.025;
        py = 0.08;
        va = 'bottom';
    end

    text(ax,px,py,panelLabels{k}, ...
        'Units','normalized', ...
        'HorizontalAlignment',ha, ...
        'VerticalAlignment',va, ...
        'FontName',FONT, ...
        'FontSize',15, ...
        'FontWeight','bold');

end

fprintf('Contour data checks: %d/3 PASS\n', ...
    contourChecks);

fprintf('Curve data checks: %d/15 PASS\n', ...
    curveChecks);

assert(contourChecks==3);
assert(curveChecks==15);

%% 5. Remove any copied legends

lgds = findall(fig,'Type','legend');

delete(lgds);

%% 6. Common contour legend

lax1 = axes('Parent',fig, ...
    'Units','normalized', ...
    'Position',[0.18 0.505 0.64 0.035], ...
    'XLim',[0 1], ...
    'YLim',[0 1], ...
    'Visible','off');

hold(lax1,'on');

plot(lax1,[0.13 0.22],[0.5 0.5], ...
    'Color',colors(1,:), ...
    'LineWidth',2.0);

text(lax1,0.24,0.5,'FDM (u = 0.5)', ...
    'FontName',FONT, ...
    'FontSize',12, ...
    'VerticalAlignment','middle');

plot(lax1,[0.55 0.64],[0.5 0.5], ...
    '--','Color',[0.80 0.15 0.12], ...
    'LineWidth',1.8);

text(lax1,0.66,0.5,'Equal-area Wulff', ...
    'FontName',FONT, ...
    'FontSize',12, ...
    'VerticalAlignment','middle');

%% 7. Common numerical diagnostic legend

lax2 = axes('Parent',fig, ...
    'Units','normalized', ...
    'Position',[0.075 0.040 0.90 0.055], ...
    'XLim',[0 1], ...
    'YLim',[0 1], ...
    'Visible','off');

hold(lax2,'on');

legendX = [0.015 0.265 0.515 0.765];

for m = 1:4

    x0 = legendX(m);

    plot(lax2,[x0 x0+0.045], ...
        [0.5 0.5], ...
        'Color',colors(m,:), ...
        'LineStyle',styles{m}, ...
        'LineWidth',1.9);

    plot(lax2,x0+0.0225,0.5, ...
        markers{m}, ...
        'MarkerSize',6, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',colors(m,:), ...
        'LineStyle','none');

    text(lax2,x0+0.055,0.5, ...
        caseLabels{m}, ...
        'FontName',FONT, ...
        'FontSize',11, ...
        'Interpreter','tex', ...
        'VerticalAlignment','middle');

end

drawnow;

%% 8. Export publication figure

NAME = 'Fig_Wulff_Validation';

exportgraphics(fig, ...
    fullfile(OUT,[NAME '.pdf']), ...
    'ContentType','vector', ...
    'BackgroundColor','white');

exportgraphics(fig, ...
    fullfile(OUT,[NAME '.png']), ...
    'Resolution',600, ...
    'BackgroundColor','white');

savefig(fig,fullfile(OUT,[NAME '.fig']));

%% 9. Copy verified numerical provenance

dataFiles = {
    'E03_2_History.csv'
    'E03_2_Summary.csv'
    'E03_2_Refinement.csv'
};

for j = 1:numel(dataFiles)

    assert(isfile(fullfile(SRC,dataFiles{j})));

    copyfile(fullfile(SRC,dataFiles{j}), ...
        fullfile(OUT,dataFiles{j}));

end

fid = fopen(fullfile(OUT,'Verification.txt'),'w');

assert(fid>0);

fprintf(fid,'M02.2b Wulff validation figure\n');
fprintf(fid,'Original figure: %s\n',FILE);
fprintf(fid,'Contour data checks: %d/3 PASS\n', ...
    contourChecks);
fprintf(fid,'Curve data checks: %d/15 PASS\n', ...
    curveChecks);
fprintf(fid,'Original numerical data preserved.\n');
fprintf(fid,'Shape-error axis displayed logarithmically.\n');
fprintf(fid,'No additional simulations performed.\n');

fclose(fid);

close(oldFig);
close(fig);

fprintf('\nOutput directory:\n%s\n',OUT);

fprintf('\n===== M02.2b COMPLETED SUCCESSFULLY =====\n');

