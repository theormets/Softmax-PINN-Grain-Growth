
clear;
clc;
close all;

%% M02.4 - Anisotropic PINN kinetics and TJ accuracy

WORK = fileparts(fileparts(mfilename('fullpath')));

SRC = fullfile(WORK,'05_Results','E03_Final', ...
    'run_20261212_083543_194');

runID = char(datetime('now', ...
    'Format','yyyyMMdd_HHmmss_SSS'));

OUT = fullfile(WORK,'10_Final_Manuscript', ...
    '02_Figures','Main', ...
    'M02_4_Anisotropic_PINN_Kinetics_v2',runID);

mkdir(OUT);

fprintf('\n===== M02.4 ANISOTROPIC PINN KINETICS =====\n');

%% 1. Load verified physical data

FILE = fullfile(SRC,'E03_6_Physical.csv');

assert(isfile(FILE),'Verified source CSV missing.');

T = readtable(FILE,'TextType','string');

assert(height(T)==108, ...
    'Unexpected number of source records.');

fprintf('Original records: %d\n',height(T));

requiredVars = {
    'Model','Time','Side','Area', ...
    'Angle1','RefAngle1', ...
    'TJPositionError','TJAngleMAE', ...
    'Valid','Seed'
};

assert(all(ismember(requiredVars, ...
    T.Properties.VariableNames)), ...
    'Required columns missing.');

%% 2. Select upper triple junction

U = T(T.Side==1,:);

assert(height(U)==54, ...
    'Unexpected number of upper-TJ records.');

models = ["NAC_U","NAC_I","NAC_ITJ"];

seeds = [2026 2027 2028];

times = unique(U.Time);

times = sort(times(:));

assert(numel(times)==6);

assert(isequal(times,(0:5)'));

assert(all(U.Valid==1), ...
    'Invalid upper TJ measurement detected.');

fprintf('Upper TJ records: %d\n',height(U));

fprintf('Training seeds: ');
disp(seeds);

fprintf('Evaluation times: ');
disp(times');

%% 3. Verify area consistency between both junction rows

for m = 1:3

    for j = 1:3

        for q = 1:numel(times)

            ix = T.Model==models(m) & ...
                 T.Seed==seeds(j) & ...
                 T.Time==times(q);

            V = T(ix,:);

            assert(height(V)==2, ...
                'Expected upper and lower TJ rows.');

            assert(numel(unique(V.Side))==2);

            assert(max(V.Area)-min(V.Area)<1e-10, ...
                'Area values differ between TJ rows.');

        end

    end

end

fprintf('Area duplication consistency: PASS\n');

%% 4. Extract individual seed observations

nT = numel(times);

nModels = numel(models);

nSeeds = numel(seeds);

metricNames = {
    'Area'
    'Angle1'
    'TJPositionError'
    'TJAngleMAE'
};

DATA = nan(nT,nModels,nSeeds,4);

refAngle = nan(nT,1);

for q = 1:nT

    R = U(U.Time==times(q),:);

    assert(height(R)==9);

    assert(max(R.RefAngle1)-min(R.RefAngle1)<1e-8, ...
        'FDM reference angle differs across models.');

    refAngle(q) = mean(R.RefAngle1);

    for m = 1:nModels

        for j = 1:nSeeds

            ix = U.Model==models(m) & ...
                 U.Seed==seeds(j) & ...
                 U.Time==times(q);

            assert(nnz(ix)==1, ...
                'Missing or duplicated seed record.');

            V = U(ix,:);

            for p = 1:4

                DATA(q,m,j,p) = ...
                    V.(metricNames{p});

            end

        end

    end

end

assert(all(isfinite(DATA(:))), ...
    'Non-finite diagnostic values.');

fprintf('Individual metric extraction: PASS\n');

%% 5. Recover FDM grain area

% AreaError is not used to reconstruct the reference,
% because its sign convention must not be assumed.
% Instead, recover the FDM area directly from the
% previously verified E03.3 FDM figure.

FDMFIG = fullfile(WORK, ...
    '04_Additional_Experiments', ...
    'E03_Anisotropic_GB', ...
    'E03_3_20261211_154718_478', ...
    'E03_3_Evolution.fig');

assert(isfile(FDMFIG));

f0 = openfig(FDMFIG,'invisible');

aa = findall(f0,'Type','axes');

areaAxis = gobjects(0);

for k = 1:numel(aa)

    if strcmp(string(aa(k).YLabel.String), ...
            "Central grain area")

        areaAxis(end+1) = aa(k);

    end

end

assert(numel(areaAxis)==1, ...
    'Unable to identify FDM area axis.');

h = findall(areaAxis,'Type','line');

match = strcmp({h.DisplayName}, ...
    'epsilon=0.04');

assert(nnz(match)==1, ...
    'Unable to identify anisotropic FDM curve.');

hf = h(match);

[refTime,ord] = sort(hf.XData(:));

refArea = hf.YData(:);

refArea = refArea(ord);

assert(isequal(refTime,times), ...
    'FDM and PINN evaluation times differ.');

assert(abs(refArea(1)-0.2835)<1e-10);

assert(abs(refArea(end)-0.2467)<1e-10);

close(f0);

fprintf('FDM area source verification: PASS\n');

fprintf('Initial FDM area: %.6f\n',refArea(1));

fprintf('Final FDM area: %.6f\n',refArea(end));

%% 6. Compute means and sample standard deviations

MU = squeeze(mean(DATA,3));

SD = squeeze(std(DATA,0,3));

fprintf('\n===== FINAL-TIME STATISTICS =====\n');

for m = 1:3

    fprintf('\n%s\n',char(models(m)));

    for p = 1:4

        fprintf('%s: %.8f +/- %.8f\n', ...
            metricNames{p}, ...
            MU(end,m,p),SD(end,m,p));

    end

end

%% 7. Publication settings

FONT = 'Arial';

colors = [
    0.0000 0.4470 0.7410
    0.8500 0.3250 0.0980
    0.1800 0.5800 0.3000
];

markers = {'o','s','^'};

panelLabels = {'(a)','(b)','(c)','(d)'};

yLabels = {
    'Central grain area'
    'Upper TJ sector angle (°)'
    'Upper TJ position error'
    'Upper TJ angle MAE (°)'
};

fig = figure('Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 26 20], ...
    'Visible','off');

lefts = [0.105 0.600];

rowBottoms = [0.600 0.155];

axWidth = 0.350;

axHeight = 0.350;

axs = gobjects(4,1);

%% 8. Generate four panels

for p = 1:4

    row = ceil(p/2);

    col = mod(p-1,2)+1;

    ax = axes('Parent',fig, ...
        'Units','normalized', ...
        'Position',[lefts(col), ...
        rowBottoms(row),axWidth,axHeight]);

    axs(p) = ax;

    hold(ax,'on');

    %% Shaded statistical variation

    for m = 1:3

        mu = MU(:,m,p);

        sd = SD(:,m,p);

        lower = mu-sd;

        upper = mu+sd;

        % Display the actual mean +/- SD interval,
        % without clipping or modifying its values.

        patch(ax, ...
            [times;flipud(times)], ...
            [lower;flipud(upper)], ...
            colors(m,:), ...
            'FaceAlpha',0.10, ...
            'EdgeColor','none', ...
            'HandleVisibility','off');

    end

    %% FDM reference curves

    if p==1

        plot(ax,times,refArea, ...
            'k--','LineWidth',2.4, ...
            'HandleVisibility','off');

    elseif p==2

        plot(ax,times,refAngle, ...
            'k--','LineWidth',2.4, ...
            'HandleVisibility','off');

    end

    %% PINN mean curves

    for m = 1:3

        plot(ax,times,MU(:,m,p), ...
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

    xlim(ax,[0 5]);

    xticks(ax,0:1:5);

    xlabel(ax,'Time', ...
        'FontName',FONT, ...
        'FontSize',15, ...
        'FontWeight','bold');

    ylabel(ax,yLabels{p}, ...
        'FontName',FONT, ...
        'FontSize',15, ...
        'FontWeight','bold');

    grid(ax,'on');

    ax.GridAlpha = 0.10;

    ax.XMinorGrid = 'off';

    ax.YMinorGrid = 'off';

    %% Preserve complete statistical bands

    Y = [
        reshape(MU(:,:,p)-SD(:,:,p),[],1)
        reshape(MU(:,:,p)+SD(:,:,p),[],1)
    ];

    if p==1
        Y = [Y;refArea];
    elseif p==2
        Y = [Y;refAngle];
    end

    ymin = min(Y);

    ymax = max(Y);

    dy = ymax-ymin;

    if dy<=0
        dy = max(abs(ymax),1)*0.1;
    end

    ylim(ax,[ymin-0.08*dy ymax+0.12*dy]);

    %% Panel labels outside plotting region
    % This prevents labels from obscuring curves.

    text(ax,0,1.025,panelLabels{p}, ...
        'Units','normalized', ...
        'FontName',FONT, ...
        'FontSize',16, ...
        'FontWeight','bold', ...
        'HorizontalAlignment','left', ...
        'VerticalAlignment','bottom', ...
        'Clipping','off');

end

%% 9. Common legend with explicit spacing

lax = axes('Parent',fig, ...
    'Units','normalized', ...
    'Position',[0.075 0.012 0.90 0.075], ...
    'XLim',[0 1], ...
    'YLim',[0 1], ...
    'Visible','off');

hold(lax,'on');

legendX = [0.025 0.255 0.490 0.725];

plot(lax,[legendX(1) legendX(1)+0.065], ...
    [0.70 0.70],'k--', ...
    'LineWidth',2.4);

text(lax,legendX(1)+0.080,0.70,'FDM', ...
    'FontName',FONT, ...
    'FontSize',14, ...
    'VerticalAlignment','middle');

legendNames = {'NAC-U','NAC-I','NAC-ITJ'};

for m = 1:3

    x0 = legendX(m+1);

    plot(lax,[x0 x0+0.065], ...
        [0.70 0.70], ...
        'Color',colors(m,:), ...
        'LineWidth',2.2);

    plot(lax,x0+0.0325,0.70, ...
        markers{m}, ...
        'MarkerSize',7, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',colors(m,:), ...
        'LineStyle','none');

    text(lax,x0+0.080,0.70, ...
        legendNames{m}, ...
        'FontName',FONT, ...
        'FontSize',14, ...
        'VerticalAlignment','middle');

end

text(lax,0.5,0.05, ...
    'Shaded regions: mean \pm SD (3 seeds)', ...
    'Interpreter','tex', ...
    'FontName',FONT, ...
    'FontSize',14, ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom');

drawnow;

%% 10. Save numerical provenance

rows = cell(0,6);

for p = 1:4

    for m = 1:3

        for q = 1:nT

            rows(end+1,:) = {
                char(models(m)), ...
                metricNames{p}, ...
                times(q), ...
                nSeeds, ...
                MU(q,m,p), ...
                SD(q,m,p)
            };

        end

    end

end

Summary = cell2table(rows, ...
    'VariableNames', ...
    {'Model','Metric','Time','N','Mean','SD'});

assert(height(Summary)==72);

writetable(U, ...
    fullfile(OUT,'Verified_UpperTJ_Data.csv'));

writetable(Summary, ...
    fullfile(OUT,'Figure_MeanSD.csv'));

Reference = table(times,refArea,refAngle, ...
    'VariableNames', ...
    {'Time','Area','UpperTJAngle'});

writetable(Reference, ...
    fullfile(OUT,'FDM_Reference.csv'));

%% 11. Export publication figures

NAME = 'Fig_Anisotropic_PINN_Kinetics';

exportgraphics(fig, ...
    fullfile(OUT,[NAME '.pdf']), ...
    'ContentType','vector', ...
    'BackgroundColor','white');

exportgraphics(fig, ...
    fullfile(OUT,[NAME '.png']), ...
    'Resolution',600, ...
    'BackgroundColor','white');

savefig(fig,fullfile(OUT,[NAME '.fig']));

%% 12. Verification report

fid = fopen(fullfile(OUT,'Verification.txt'),'w');

assert(fid>0);

fprintf(fid,'M02.4 Anisotropic PINN kinetics\n');

fprintf(fid,'Source: %s\n',FILE);

fprintf(fid,'FDM area source: %s\n',FDMFIG);

fprintf(fid,'Original records: %d\n',height(T));

fprintf(fid,'Upper TJ records: %d\n',height(U));

fprintf(fid,'Statistical summary records: %d\n', ...
    height(Summary));

fprintf(fid,'Training seeds: 2026, 2027, 2028\n');

fprintf(fid,'All upper TJ measurements valid.\n');

fprintf(fid,'Area duplication check: PASS\n');

fprintf(fid,'FDM reference verification: PASS\n');

fprintf(fid,'Mean and sample SD computed.\n');

fprintf(fid,'Original numerical data preserved.\n');

fprintf(fid,'No new simulations performed.\n');

fclose(fid);

close(fig);

fprintf('\nOutput directory:\n%s\n',OUT);

fprintf('\n===== M02.4 COMPLETED SUCCESSFULLY =====\n');

