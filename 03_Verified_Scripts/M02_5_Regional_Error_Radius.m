
clear;
clc;
close all;

%% M02.5 - Regional error and TJ radius sensitivity

WORK = fileparts(fileparts(mfilename('fullpath')));

SRC = fullfile(WORK,'05_Results','E03_Final', ...
    'run_20261212_083543_194');

runID = char(datetime('now', ...
    'Format','yyyyMMdd_HHmmss_SSS'));

OUT = fullfile(WORK,'10_Final_Manuscript', ...
    '02_Figures','Main', ...
    'M02_5_Regional_Error_Radius',runID);

mkdir(OUT);

fprintf('\n===== M02.5 REGIONAL ERROR AND RADIUS =====\n');

%% 1. Load verified numerical sources

T = readtable(fullfile(SRC, ...
    'E03_8_RegionalErrors.csv'), ...
    'TextType','string');

S = readtable(fullfile(SRC, ...
    'E03_8_RegionalSummary.csv'), ...
    'TextType','string');

R = readtable(fullfile(SRC, ...
    'E03_8_RadiusSummary.csv'), ...
    'TextType','string');

assert(height(T)==162, ...
    'Unexpected regional data count.');

assert(height(S)==54, ...
    'Unexpected regional summary count.');

assert(height(R)==12, ...
    'Unexpected radius summary count.');

fprintf('Individual regional records: %d\n',height(T));
fprintf('Regional summary records: %d\n',height(S));
fprintf('Radius summary records: %d\n',height(R));

disp(unique(T.Region));
disp(unique(R.Radius));

%% 2. Identify regions

models = ["NAC_U","NAC_I","NAC_ITJ"];

seeds = [2026 2027 2028];

times = sort(unique(T.Time));

radii = sort(unique(R.Radius));

assert(isequal(times(:),(0:5)'));

assert(numel(radii)==4);

availableRegions = unique(T.Region);

assert(any(availableRegions=="Bulk"));
assert(any(availableRegions=="Interface_nonTJ"));

tjRegion = availableRegions( ...
    availableRegions~="Bulk" & ...
    availableRegions~="Interface_nonTJ");

assert(numel(tjRegion)==1, ...
    'Unable to uniquely identify TJ region.');

regions = ["Bulk","Interface_nonTJ",tjRegion];

fprintf('\nRegion classification:\n');

disp(regions);

%% 3. Independently recompute regional statistics

MU = nan(6,3,3);
SD = nan(6,3,3);

maxMeanDifference = 0;
maxSDDifference = 0;

checks = 0;

for p = 1:3

    for m = 1:3

        for q = 1:numel(times)

            ix = T.Region==regions(p) & ...
                 T.Model==models(m) & ...
                 T.Time==times(q);

            V = T(ix,:);

            assert(height(V)==3);

            assert(isequal(sort(V.Seed(:)), ...
                seeds(:)));

            assert(all(isfinite(V.RMSE)));

            assert(all(V.RMSE>=0));

            assert(all(V.GridPoints>0));

            mu = mean(V.RMSE);

            sd = std(V.RMSE,0);

            MU(q,m,p) = mu;

            SD(q,m,p) = sd;

            is = S.Region==regions(p) & ...
                 S.Model==models(m) & ...
                 S.Time==times(q);

            assert(nnz(is)==1);

            assert(S.GroupCount(is)==3);

            dm = abs(mu-S.mean_RMSE(is));

            ds = abs(sd-S.std_RMSE(is));

            maxMeanDifference = max( ...
                maxMeanDifference,dm);

            maxSDDifference = max( ...
                maxSDDifference,ds);

            checks = checks+1;

        end

    end

end

assert(checks==54);

assert(maxMeanDifference<1e-9);

assert(maxSDDifference<1e-9);

fprintf('\nRegional statistical checks: %d/54 PASS\n', ...
    checks);

fprintf('Maximum mean difference: %.12e\n', ...
    maxMeanDifference);

fprintf('Maximum SD difference: %.12e\n', ...
    maxSDDifference);

%% 4. Extract radius-sensitivity statistics

RMU = nan(numel(radii),3);

RSD = nan(numel(radii),3);

radiusChecks = 0;

for m = 1:3

    for q = 1:numel(radii)

        ix = R.Model==models(m) & ...
             abs(R.Radius-radii(q))<1e-12;

        assert(nnz(ix)==1);

        assert(R.GroupCount(ix)==3);

        RMU(q,m) = R.mean_mean_AngleMAE(ix);

        RSD(q,m) = R.std_mean_AngleMAE(ix);

        assert(isfinite(RMU(q,m)));

        assert(isfinite(RSD(q,m)));

        assert(RMU(q,m)>=0);

        assert(RSD(q,m)>=0);

        radiusChecks = radiusChecks+1;

    end

end

fprintf('Radius summary checks: %d/12 PASS\n', ...
    radiusChecks);

fprintf('\n===== RADIUS MEASUREMENT VALIDITY =====\n');

disp(R(:,{'Model','Radius', ...
    'mean_sum_Valid','min_sum_Valid'}));

%% 5. Print final-time regional statistics

fprintf('\n===== FINAL-TIME REGIONAL RMSE =====\n');

for p = 1:3

    fprintf('\nRegion: %s\n',char(regions(p)));

    for m = 1:3

        fprintf('%s: %.8e +/- %.8e\n', ...
            char(models(m)), ...
            MU(end,m,p),SD(end,m,p));

    end

end

fprintf('\n===== FINAL-TIME PAIRED REDUCTIONS =====\n');

% Positive value means that NAC-ITJ reduces RMSE.
% Negative value means that NAC-ITJ increases RMSE.

for p = 1:3

    A = T(T.Region==regions(p) & ...
          T.Model=="NAC_I" & ...
          T.Time==times(end),:);

    B = T(T.Region==regions(p) & ...
          T.Model=="NAC_ITJ" & ...
          T.Time==times(end),:);

    A = sortrows(A,'Seed');
    B = sortrows(B,'Seed');

    assert(isequal(A.Seed,B.Seed));

    assert(all(A.RMSE>0));

    reduction = 100*(A.RMSE-B.RMSE)./A.RMSE;

    fprintf('%s: %.4f %% +/- %.4f %%\n', ...
        char(regions(p)), ...
        mean(reduction),std(reduction,0));

end

%% 6. Publication configuration

FONT = 'Arial';

colors = [
    0.0000 0.4470 0.7410
    0.8500 0.3250 0.0980
    0.1800 0.5800 0.3000
];

markers = {'o','s','^'};

modelLabels = {'NAC-U','NAC-I','NAC-ITJ'};

panelLabels = {'(a)','(b)','(c)','(d)'};

yLabels = {
    'Bulk RMSE'
    'Non-TJ interface RMSE'
    'TJ-region RMSE'
    'TJ angle MAE (°)'
};

fig = figure('Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 26 21], ...
    'Visible','off');

lefts = [0.110 0.600];

rowBottoms = [0.610 0.165];

axWidth = 0.350;

axHeight = 0.335;

axs = gobjects(4,1);

%% 7. Generate four publication panels

for p = 1:4

    row = ceil(p/2);

    col = mod(p-1,2)+1;

    ax = axes('Parent',fig, ...
        'Units','normalized', ...
        'Position',[lefts(col), ...
        rowBottoms(row),axWidth,axHeight]);

    axs(p) = ax;

    hold(ax,'on');

    if p<=3

        X = times(:);

        Y = MU(:,:,p);

        E = SD(:,:,p);

    else

        X = radii(:);

        Y = RMU;

        E = RSD;

    end

    %% Shaded sample standard deviation

    for m = 1:3

        lower = Y(:,m)-E(:,m);

        upper = Y(:,m)+E(:,m);

        patch(ax, ...
            [X;flipud(X)], ...
            [lower;flipud(upper)], ...
            colors(m,:), ...
            'FaceAlpha',0.10, ...
            'EdgeColor','none', ...
            'HandleVisibility','off');

    end

    %% Mean curves

    for m = 1:3

        plot(ax,X,Y(:,m), ...
            'Color',colors(m,:), ...
            'LineWidth',2.2, ...
            'Marker',markers{m}, ...
            'MarkerSize',7, ...
            'MarkerFaceColor','w', ...
            'MarkerEdgeColor',colors(m,:), ...
            'HandleVisibility','off');

    end

    %% Axis formatting

    set(ax, ...
        'FontName',FONT, ...
        'FontSize',13, ...
        'LineWidth',1.0, ...
        'TickDir','out', ...
        'Box','on', ...
        'Layer','top');

    ylabel(ax,yLabels{p}, ...
        'FontName',FONT, ...
        'FontSize',15, ...
        'FontWeight','bold');

    if p<=3

        xlim(ax,[0 5]);

        xticks(ax,0:1:5);

        xlabel(ax,'Time', ...
            'FontSize',15, ...
            'FontWeight','bold');

    else

        dx = max(X)-min(X);

        xlim(ax,[min(X)-0.06*dx ...
                 max(X)+0.06*dx]);

        xticks(ax,X);

        xtickformat(ax,'%.2f');

        xlabel(ax,'TJ diagnostic radius', ...
            'FontSize',15, ...
            'FontWeight','bold');

    end

    %% Preserve complete mean +/- SD ranges

    low = min(Y-E,[],'all');

    high = max(Y+E,[],'all');

    dy = high-low;

    if dy<=0
        dy = max(abs(high),1)*0.1;
    end

    ymin = min(0,low-0.05*dy);

    ymax = high+0.12*dy;

    ylim(ax,[ymin ymax]);

    grid(ax,'on');

    ax.GridAlpha = 0.10;

    ax.XMinorGrid = 'off';

    ax.YMinorGrid = 'off';

    %% Panel labels outside axes

    text(ax,0,1.025,panelLabels{p}, ...
        'Units','normalized', ...
        'FontName',FONT, ...
        'FontSize',16, ...
        'FontWeight','bold', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom', ...
        'Clipping','off');

end

%% 8. Common legend

lax = axes('Parent',fig, ...
    'Units','normalized', ...
    'Position',[0.15 0.015 0.75 0.078], ...
    'XLim',[0 1], ...
    'YLim',[0 1], ...
    'Visible','off');

hold(lax,'on');

legendX = [0.035 0.365 0.695];

for m = 1:3

    x0 = legendX(m);

    plot(lax,[x0 x0+0.10], ...
        [0.75 0.75], ...
        'Color',colors(m,:), ...
        'LineWidth',2.2);

    plot(lax,x0+0.05,0.75, ...
        markers{m}, ...
        'MarkerSize',7, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',colors(m,:), ...
        'LineStyle','none');

    text(lax,x0+0.12,0.75, ...
        modelLabels{m}, ...
        'FontName',FONT, ...
        'FontSize',14, ...
        'VerticalAlignment','middle');

end

text(lax,0.5,0.06, ...
    'Shaded regions: mean \pm SD (3 seeds)', ...
    'Interpreter','tex', ...
    'FontName',FONT, ...
    'FontSize',14, ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom');

drawnow;

%% 9. Export publication files

NAME = 'Fig_Regional_Error_Radius_Sensitivity';

exportgraphics(fig, ...
    fullfile(OUT,[NAME '.pdf']), ...
    'ContentType','vector', ...
    'BackgroundColor','white');

exportgraphics(fig, ...
    fullfile(OUT,[NAME '.png']), ...
    'Resolution',600, ...
    'BackgroundColor','white');

savefig(fig,fullfile(OUT,[NAME '.fig']));

%% 10. Preserve original numerical sources

dataFiles = {
    'E03_8_RegionalErrors.csv'
    'E03_8_RegionalSummary.csv'
    'E03_8_RadiusSummary.csv'
};

for j = 1:numel(dataFiles)

    copyfile(fullfile(SRC,dataFiles{j}), ...
        fullfile(OUT,dataFiles{j}));

end

%% 11. Verification report

fid = fopen(fullfile(OUT,'Verification.txt'),'w');

assert(fid>0);

fprintf(fid,'M02.5 Regional error and radius sensitivity\n');

fprintf(fid,'Source: %s\n',SRC);

fprintf(fid,'Regional individual records: %d\n', ...
    height(T));

fprintf(fid,'Regional summary records: %d\n', ...
    height(S));

fprintf(fid,'Radius summary records: %d\n', ...
    height(R));

fprintf(fid,'Regional statistical checks: %d/54 PASS\n', ...
    checks);

fprintf(fid,'Maximum mean difference: %.12e\n', ...
    maxMeanDifference);

fprintf(fid,'Maximum SD difference: %.12e\n', ...
    maxSDDifference);

fprintf(fid,'Radius summary structural checks: %d/12 PASS\n', ...
    radiusChecks);

fprintf(fid,'Radius values plotted from verified summary.\n');

fprintf(fid,'Original numerical data preserved.\n');

fprintf(fid,'No new simulations performed.\n');

fclose(fid);

close(fig);

fprintf('\nOutput directory:\n%s\n',OUT);

fprintf('\n===== M02.5 COMPLETED SUCCESSFULLY =====\n');

