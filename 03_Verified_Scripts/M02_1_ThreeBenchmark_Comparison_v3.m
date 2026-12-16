
clear;
clc;
close all;

%% M02.1 - Publication-quality three-benchmark comparison

BASE = '/data/SG/matlab_results/PFM_matlab/NN/GPU_based/3_phase/Uniform_vs_biased_coll/publish_code';

WORK = fullfile(BASE,'AC_PINN_2026_Verified_Work');

SRC = fullfile(WORK,'05_Results','E03_Final', ...
    'run_20261212_083543_194');

runID = char(datetime('now', ...
    'Format','yyyyMMdd_HHmmss_SSS'));

OUT = fullfile(WORK,'10_Final_Manuscript', ...
    '02_Figures','Main','M02_1_ThreeBenchmarks_v3',runID);

if ~exist(OUT,'dir')
    mkdir(OUT);
end

fprintf('\n===== M02.1 THREE-BENCHMARK FIGURE =====\n');

%% 1. Load verified data

T = readtable(fullfile(SRC, ...
    'E03_7_ThreeBenchmarks.csv'), ...
    'TextType','string');

S = readtable(fullfile(SRC, ...
    'E03_7_ThreeBenchmarkSummary.csv'), ...
    'TextType','string');

assert(height(T)==162, ...
    'Unexpected individual metric row count.');

assert(height(S)==54, ...
    'Unexpected summary metric row count.');

fprintf('Individual metric records: %d\n',height(T));
fprintf('Summary metric records: %d\n',height(S));

disp(unique(T.Geometry));
disp(unique(T.Model));
disp(unique(T.Metric));

%% 2. Plot configuration

geometries = ["Circular","Elliptical","Anisotropic"];

models = ["NAC_U","NAC_I","NAC_ITJ"];

seeds = [2026 2027 2028];

metricNames = [
    "FinalRMSE"
    "FinalInterfaceRMSE"
    "FinalAreaRelativeErrorPct"
    "R2SlopeErrorPct"
    "MeanTJAngleMAE"
    "MeanTJPositionError"
];

yLabels = {
    'Field RMSE'
    'Interface RMSE'
    'Area error (%)'
    'Kinetic slope error (%)'
    'TJ angle MAE (°)'
    'TJ position error'
};

panelLabels = {'(a)','(b)','(c)', ...
               '(d)','(e)','(f)'};

colors = [
    0.0000 0.4470 0.7410
    0.8500 0.3250 0.0980
    0.1800 0.5800 0.3000
];

seedMarkers = {'o','s','^'};

groupCenters = [1 2 3];

modelOffsets = [-0.24 0 0.24];

seedOffsets = [-0.042 0 0.042];

FONT = 'Arial';

%% 3. Verify metric statistics

maxMeanDifference = 0;
maxSDDifference = 0;

for k = 1:numel(metricNames)

    for g = 1:numel(geometries)

        for m = 1:numel(models)

            mask = T.Geometry==geometries(g) & ...
                   T.Model==models(m) & ...
                   T.Metric==metricNames(k);

            rows = T(mask,:);

            assert(height(rows)==3, ...
                'Incorrect seed count for %s / %s / %s', ...
                char(geometries(g)),char(models(m)), ...
                char(metricNames(k)));

            assert(isequal(sort(rows.Seed(:)),seeds(:)), ...
                'Unexpected seed identifiers.');

            assert(all(isfinite(rows.Value)), ...
                'Non-finite metric values.');

            smask = S.Geometry==geometries(g) & ...
                    S.Model==models(m) & ...
                    S.Metric==metricNames(k);

            assert(nnz(smask)==1, ...
                'Summary row missing or duplicated.');

            assert(S.GroupCount(smask)==3);

            dMean = abs(mean(rows.Value) - ...
                        S.mean_Value(smask));

            dSD = abs(std(rows.Value,0) - ...
                      S.std_Value(smask));

            maxMeanDifference = max(maxMeanDifference,dMean);
            maxSDDifference = max(maxSDDifference,dSD);

        end

    end

end

fprintf('Maximum mean difference: %.4e\n',maxMeanDifference);
fprintf('Maximum SD difference: %.4e\n',maxSDDifference);

assert(maxMeanDifference<1e-9, ...
    'Mean verification failed.');

assert(maxSDDifference<1e-9, ...
    'Standard deviation verification failed.');

fprintf('Statistical verification: PASS\n');

%% 4. Create publication figure

fig = figure('Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 30 18], ...
    'Visible','off');

tl = tiledlayout(fig,2,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

axs = gobjects(6,1);
hModel = gobjects(3,1);
hSeed = gobjects(3,1);

for k = 1:6

    ax = nexttile(tl);
    axs(k) = ax;

    hold(ax,'on');

    metric = metricNames(k);

    metricValues = T.Value(T.Metric==metric);

    for g = 1:3

        for m = 1:3

            mask = T.Geometry==geometries(g) & ...
                   T.Model==models(m) & ...
                   T.Metric==metric;

            rows = T(mask,:);

            values = rows.Value;

            mu = mean(values);
            sd = std(values,0);

            xpos = groupCenters(g)+modelOffsets(m);

            % Individual seed observations

            for j = 1:3

                value = rows.Value(rows.Seed==seeds(j));

                plot(ax,xpos+seedOffsets(j),value, ...
                    seedMarkers{j}, ...
                    'LineStyle','none', ...
                    'MarkerSize',5.5, ...
                    'MarkerFaceColor',colors(m,:), ...
                    'MarkerEdgeColor',colors(m,:), ...
                    'HandleVisibility','off');

            end

            % Mean and sample standard deviation

            errorbar(ax,xpos,mu,sd, ...
                'Color',colors(m,:), ...
                'LineStyle','none', ...
                'LineWidth',1.5, ...
                'CapSize',7, ...
                'HandleVisibility','off');

            plot(ax,xpos,mu,'d', ...
                'MarkerSize',7.5, ...
                'MarkerFaceColor','w', ...
                'MarkerEdgeColor',colors(m,:), ...
                'LineWidth',1.6, ...
                'HandleVisibility','off');

        end

    end

    %% Axis formatting

    switch k
        case 1
            yticks(ax,0:0.01:0.06);
        case 2
            yticks(ax,0:0.04:0.20);
        case 3
            yticks(ax,0:5:25);
        case 4
            yticks(ax,0:50:150);
        case 5
            yticks(ax,0:5:25);
        case 6
            yticks(ax,0:0.01:0.05);
    end


    xlim(ax,[0.53 3.47]);

    ymax = max(metricValues);

    % Include complete error bars in limits.

    ss = S(S.Metric==metric,:);

    ymax = max([ymax; ...
                ss.mean_Value+ss.std_Value]);

    ylim(ax,[0 ymax*1.16]);

    xline(ax,1.5,':', ...
        'Color',[0.65 0.65 0.65], ...
        'LineWidth',0.8, ...
        'HandleVisibility','off');

    xline(ax,2.5,':', ...
        'Color',[0.65 0.65 0.65], ...
        'LineWidth',0.8, ...
        'HandleVisibility','off');

    xticks(ax,[1 2 3]);

    xticklabels(ax,{ ...
        'Circular (I)', ...
        'Elliptical (I)', ...
        'Circular (A)'});

    xtickangle(ax,0);

    ylabel(ax,yLabels{k}, ...
        'FontName',FONT, ...
        'FontSize',13, ...
        'FontWeight','bold');

    set(ax, ...
        'FontName',FONT, ...
        'FontSize',11, ...
        'LineWidth',1.0, ...
        'TickDir','out', ...
        'Box','on', ...
        'Layer','top');

    grid(ax,'on');

    ax.XGrid = 'off';
    ax.YGrid = 'on';
    ax.GridAlpha = 0.08;

    text(ax,0.025,0.965,panelLabels{k}, ...
        'Units','normalized', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','top', ...
        'FontName',FONT, ...
        'FontSize',15, ...
        'FontWeight','bold');

end

%% 5. Common legend

ax = axs(1);

for m = 1:3

    hModel(m) = plot(ax,nan,nan,'d', ...
        'MarkerSize',8, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',colors(m,:), ...
        'Color',colors(m,:), ...
        'LineWidth',1.6, ...
        'LineStyle','none');

end

for j = 1:3

    hSeed(j) = plot(ax,nan,nan, ...
        seedMarkers{j}, ...
        'MarkerSize',5.5, ...
        'MarkerFaceColor',[0.25 0.25 0.25], ...
        'MarkerEdgeColor',[0.25 0.25 0.25], ...
        'LineStyle','none');

end

lgd = legend(ax,[hModel;hSeed], ...
    {'NAC-U    ','NAC-I    ','NAC-ITJ       ', ...
     'Seed 2026    ','Seed 2027    ','Seed 2028'}, ...
    'Orientation','horizontal', ...
    'NumColumns',6, ...
    'FontName',FONT, ...
    'FontSize',11, ...
    'Box','off');

lgd.Layout.Tile = 'south';

drawnow;

%% Controlled publication layout

% Remove automatic tiled positioning by moving
% axes to the parent figure.
lgd.Layout.Tile = 'none';

for k = 1:6
    axs(k).Parent = fig;
    axs(k).Units = 'normalized';
end

% Explicit normalized axes positions
lefts = [0.075 0.405 0.735];

axWidth  = 0.242;
axHeight = 0.345;

rowBottoms = [0.585 0.145];

for k = 1:6

    row = ceil(k/3);
    col = mod(k-1,3)+1;

    axs(k).Position = [ ...
        lefts(col), ...
        rowBottoms(row), ...
        axWidth, ...
        axHeight];

end

% Recreate common legend after axes repositioning
delete(lgd);

lgd = legend(axs(1),[hModel;hSeed], ...
    {'NAC-U    ','NAC-I    ','NAC-ITJ       ', ...
     'Seed 2026    ','Seed 2027    ','Seed 2028'}, ...
    'Orientation','horizontal', ...
    'NumColumns',6, ...
    'FontName',FONT, ...
    'FontSize',11, ...
    'Box','off');

lgd.Units = 'normalized';
lgd.Location = 'none';

drawnow;

lp = lgd.Position;

lp(1) = (1-lp(3))/2;
lp(2) = 0.025;

lgd.Position = lp;

drawnow;

%% 6. Export figure

name = 'Fig_ThreeBenchmark_Comparison';

exportgraphics(fig,fullfile(OUT,[name '.pdf']), ...
    'ContentType','vector', ...
    'BackgroundColor','white');

exportgraphics(fig,fullfile(OUT,[name '.png']), ...
    'Resolution',600, ...
    'BackgroundColor','white');

savefig(fig,fullfile(OUT,[name '.fig']));

%% 7. Preserve numerical provenance

writetable(T,fullfile(OUT,'Figure_Individual_Data.csv'));
writetable(S,fullfile(OUT,'Figure_Summary_Data.csv'));

fid = fopen(fullfile(OUT,'Verification.txt'),'w');

fprintf(fid,'M02.1 Three-benchmark comparison\n');
fprintf(fid,'Source: %s\n',SRC);
fprintf(fid,'Individual records: %d\n',height(T));
fprintf(fid,'Summary records: %d\n',height(S));
fprintf(fid,'Maximum mean difference: %.12e\n',maxMeanDifference);
fprintf(fid,'Maximum SD difference: %.12e\n',maxSDDifference);
fprintf(fid,'Statistical verification: PASS\n');

fclose(fid);

fprintf('\n===== OUTPUT FILES =====\n');

disp(dir(OUT));

fprintf('\nOutput directory:\n%s\n',OUT);

fprintf('\n===== M02.1 COMPLETED SUCCESSFULLY =====\n');

close(fig);

