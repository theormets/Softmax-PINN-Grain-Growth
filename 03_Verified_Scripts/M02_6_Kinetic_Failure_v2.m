
clear;
clc;
close all;

%% M02.6 - Seed-dependent kinetic prediction failure

WORK = fileparts(fileparts(mfilename('fullpath')));

SRC = fullfile(WORK,'05_Results','E03_Final', ...
    'run_20261212_083543_194');

runID = char(datetime('now', ...
    'Format','yyyyMMdd_HHmmss_SSS'));

OUT = fullfile(WORK,'10_Final_Manuscript', ...
    '02_Figures','Main', ...
    'M02_6_Kinetic_Failure_v2',runID);

mkdir(OUT);

fprintf('\n===== M02.6 KINETIC FAILURE ANALYSIS =====\n');

%% 1. Load verified numerical sources

K = readtable(fullfile(SRC, ...
    'E03_8_Kinetics.csv'), ...
    'TextType','string');

T = readtable(fullfile(SRC, ...
    'E03_6_Physical.csv'), ...
    'TextType','string');

assert(height(K)==9);
assert(height(T)==108);

models = ["NAC_U","NAC_I","NAC_ITJ"];

seeds = [2026 2027 2028];

times = (0:5)';

U = T(T.Side==1,:);

assert(height(U)==54);

assert(all(U.Valid==1));

assert(all(isfinite(K.R2Slope)));
assert(all(isfinite(K.RefR2Slope)));
assert(all(isfinite(K.R2SlopeErrorPct)));
assert(all(isfinite(K.MeanTJPositionError)));

assert(max(K.RefR2Slope)-min(K.RefR2Slope)<1e-12);

refSlope = K.RefR2Slope(1);

assert(refSlope<0, ...
    'Reference must represent grain shrinkage.');

fprintf('Kinetic records: %d\n',height(K));
fprintf('Physical records: %d\n',height(T));
fprintf('Upper TJ records: %d\n',height(U));

%% 2. Verify kinetic slope errors

calculatedErrors = 100*abs( ...
    K.R2Slope-K.RefR2Slope)./abs(K.RefR2Slope);

maxErrorDifference = max(abs( ...
    calculatedErrors-K.R2SlopeErrorPct));

assert(maxErrorDifference<1e-8);

fprintf('Kinetic slope error verification: PASS\n');

fprintf('Maximum discrepancy: %.12e\n', ...
    maxErrorDifference);

%% 3. Verify model-seed combinations

for m = 1:3
    for j = 1:3

        ix = K.Model==models(m) & ...
             K.Seed==seeds(j);

        assert(nnz(ix)==1);

    end
end

%% 4. Extract FDM reference area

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

assert(numel(areaAxis)==1);

h = findall(areaAxis,'Type','line');

ix = strcmp({h.DisplayName}, ...
    'epsilon=0.04');

assert(nnz(ix)==1);

hf = h(ix);

[refTime,ord] = sort(hf.XData(:));

refArea = hf.YData(:);

refArea = refArea(ord);

assert(isequal(refTime,times));

assert(abs(refArea(1)-0.2835)<1e-10);

assert(abs(refArea(end)-0.2467)<1e-10);

close(f0);

fprintf('FDM area verification: PASS\n');

%% 5. Individual NAC-ITJ temporal predictions

AREA = nan(6,3);
TJPOS = nan(6,3);

for j = 1:3

    for q = 1:6

        ix = U.Model=="NAC_ITJ" & ...
             U.Seed==seeds(j) & ...
             U.Time==times(q);

        assert(nnz(ix)==1);

        AREA(q,j) = U.Area(ix);

        TJPOS(q,j) = U.TJPositionError(ix);

    end

end

assert(all(isfinite(AREA(:))));
assert(all(isfinite(TJPOS(:))));

%% 6. Identify incorrect-sign predictions

failureMask = K.R2Slope.*refSlope<0;

failures = K(failureMask,:);

fprintf('\n===== INCORRECT-SIGN KINETIC CASES =====\n');

disp(failures);

assert(height(failures)==1, ...
    'Unexpected number of incorrect-sign cases.');

assert(failures.Model=="NAC_ITJ");
assert(failures.Seed==2028);

assert(AREA(end,3)>AREA(1,3));

fprintf('\n===== FAILURE CASE: NAC-ITJ SEED 2028 =====\n');

fprintf('FDM initial area: %.8f\n',refArea(1));
fprintf('FDM final area: %.8f\n',refArea(end));

fprintf('PINN initial area: %.8f\n',AREA(1,3));
fprintf('PINN final area: %.8f\n',AREA(end,3));

fprintf('FDM kinetic slope: %.10e\n',refSlope);

fprintf('PINN kinetic slope: %.10e\n', ...
    failures.R2Slope);

fprintf('Kinetic slope error: %.6f %%\n', ...
    failures.R2SlopeErrorPct);

fprintf('Mean TJ position error: %.10e\n', ...
    failures.MeanTJPositionError);

fprintf('Incorrect-sign failure verification: PASS\n');

%% 7. Publication settings

FONT = 'Arial';

modelColors = [
    0.0000 0.4470 0.7410
    0.8500 0.3250 0.0980
    0.1800 0.5800 0.3000
];

seedColors = [
    0.1800 0.5800 0.3000
    0.4940 0.1840 0.5560
    0.8000 0.1000 0.1000
];

markers = {'o','s','^'};

modelLabels = {'NAC-U','NAC-I','NAC-ITJ'};

fig = figure('Color','w', ...
    'Units','centimeters', ...
    'Position',[2 2 28 24], ...
    'Visible','off');

lefts = [0.115 0.605];

rowBottoms = [0.610 0.195];

axWidth = 0.345;

axHeight = 0.320;

axs = gobjects(4,1);

panelLabels = {'(a)','(b)','(c)','(d)'};

for p = 1:4

    row = ceil(p/2);

    col = mod(p-1,2)+1;

    axs(p) = axes('Parent',fig, ...
        'Units','normalized', ...
        'Position',[lefts(col), ...
        rowBottoms(row),axWidth,axHeight]);

    hold(axs(p),'on');

end

%% 8. Panel (a): NAC-ITJ grain area

ax = axs(1);

plot(ax,times,refArea,'k--', ...
    'LineWidth',2.4);

for j = 1:3

    plot(ax,times,AREA(:,j), ...
        'Color',seedColors(j,:), ...
        'Marker',markers{j}, ...
        'MarkerSize',7, ...
        'MarkerFaceColor','w', ...
        'LineWidth',2.2);

end

xlabel(ax,'Time');
ylabel(ax,'Central grain area');

xlim(ax,[0 5]);
xticks(ax,0:5);

%% 9. Panel (b): kinetic slopes

ax = axs(2);

offsets = [-0.22 0 0.22];

yline(ax,0,'k-', ...
    'LineWidth',1.1, ...
    'HandleVisibility','off');

yline(ax,refSlope,'k--', ...
    'LineWidth',2.2, ...
    'HandleVisibility','off');

for m = 1:3

    for j = 1:3

        ix = K.Model==models(m) & ...
             K.Seed==seeds(j);

        c = modelColors(m,:);

        if m==3 && j==3
            c = seedColors(3,:);
        end

        plot(ax,m+offsets(j),K.R2Slope(ix), ...
            markers{j}, ...
            'MarkerSize',9, ...
            'MarkerFaceColor',c, ...
            'MarkerEdgeColor',c, ...
            'LineStyle','none');

    end

end

xlim(ax,[0.5 3.5]);

xticks(ax,1:3);

xticklabels(ax,modelLabels);

ylabel(ax,'dR^2/dt');

ax.YAxis.Exponent = -3;

smin = min([K.R2Slope;refSlope;0]);

smax = max([K.R2Slope;refSlope;0]);

ds = smax-smin;

ylim(ax,[smin-0.15*ds smax+0.25*ds]);

%% 10. Panel (c): local error versus kinetic error

ax = axs(3);

for m = 1:3

    for j = 1:3

        ix = K.Model==models(m) & ...
             K.Seed==seeds(j);

        c = modelColors(m,:);

        if m==3 && j==3
            c = seedColors(3,:);
        end

        plot(ax,K.MeanTJPositionError(ix), ...
            K.R2SlopeErrorPct(ix), ...
            markers{j}, ...
            'MarkerSize',9, ...
            'MarkerFaceColor',c, ...
            'MarkerEdgeColor',c, ...
            'LineStyle','none');

    end

end

xlabel(ax,'Mean TJ position error');

ylabel(ax,'Kinetic slope error (%)');

xmax = max(K.MeanTJPositionError);

ymax = max(K.R2SlopeErrorPct);

xlim(ax,[0 1.16*xmax]);

ylim(ax,[0 1.18*ymax]);

%% 11. Panel (d): individual upper TJ position errors

ax = axs(4);

for j = 1:3

    plot(ax,times,TJPOS(:,j), ...
        'Color',seedColors(j,:), ...
        'Marker',markers{j}, ...
        'MarkerSize',7, ...
        'MarkerFaceColor','w', ...
        'LineWidth',2.2);

end

xlabel(ax,'Time');

ylabel(ax,'Upper TJ position error');

xlim(ax,[0 5]);

xticks(ax,0:5);

ylim(ax,[0 1.15*max(TJPOS(:))]);

%% 12. Common axis formatting

for p = 1:4

    ax = axs(p);

    set(ax, ...
        'FontName',FONT, ...
        'FontSize',13, ...
        'LineWidth',1.0, ...
        'TickDir','out', ...
        'Box','on', ...
        'Layer','top');

    ax.XLabel.FontName = FONT;
    ax.XLabel.FontSize = 15;
    ax.XLabel.FontWeight = 'bold';

    ax.YLabel.FontName = FONT;
    ax.YLabel.FontSize = 15;
    ax.YLabel.FontWeight = 'bold';

    grid(ax,'on');

    ax.GridAlpha = 0.10;
    ax.XMinorGrid = 'off';
    ax.YMinorGrid = 'off';

    if p == 2

        text(ax,0.97,0.97,panelLabels{p}, ...
            'Units','normalized', ...
            'FontName',FONT, ...
            'FontSize',16, ...
            'FontWeight','bold', ...
            'HorizontalAlignment','right', ...
            'VerticalAlignment','top', ...
            'Clipping','off');

    else

        text(ax,0,1.025,panelLabels{p}, ...
            'Units','normalized', ...
            'FontName',FONT, ...
            'FontSize',16, ...
            'FontWeight','bold', ...
            'HorizontalAlignment','left', ...
            'VerticalAlignment','bottom', ...
            'Clipping','off');

    end

end

%% 13. Explicitly controlled common legends

lax = axes('Parent',fig, ...
    'Units','normalized', ...
    'Position',[0.08 0.020 0.89 0.110], ...
    'XLim',[0 1], ...
    'YLim',[0 1], ...
    'Visible','off');

hold(lax,'on');

% First legend row:
% Individual NAC-ITJ seed curves

legendX = [0.015 0.245 0.485 0.725];

plot(lax,[0.015 0.075],[0.80 0.80], ...
    'k--','LineWidth',2.4);

text(lax,0.09,0.80,'FDM', ...
    'FontName',FONT, ...
    'FontSize',14, ...
    'VerticalAlignment','middle');

for j = 1:3

    x0 = legendX(j+1);

    plot(lax,[x0 x0+0.065],[0.80 0.80], ...
        'Color',seedColors(j,:), ...
        'LineWidth',2.2);

    plot(lax,x0+0.0325,0.80,markers{j}, ...
        'MarkerSize',7, ...
        'MarkerFaceColor','w', ...
        'MarkerEdgeColor',seedColors(j,:), ...
        'LineStyle','none');

    text(lax,x0+0.08,0.80, ...
        sprintf('Seed %d',seeds(j)), ...
        'FontName',FONT, ...
        'FontSize',14, ...
        'VerticalAlignment','middle');

end

% Second legend row:
% Model identity in panels (b,c)

modelX = [0.09 0.31 0.53];

for m = 1:3

    plot(lax,modelX(m),0.30,'o', ...
        'MarkerSize',8, ...
        'MarkerFaceColor',modelColors(m,:), ...
        'MarkerEdgeColor',modelColors(m,:));

    text(lax,modelX(m)+0.022,0.30, ...
        modelLabels{m}, ...
        'FontName',FONT, ...
        'FontSize',14, ...
        'VerticalAlignment','middle');

end

plot(lax,0.77,0.30,'^', ...
    'MarkerSize',9, ...
    'MarkerFaceColor',seedColors(3,:), ...
    'MarkerEdgeColor',seedColors(3,:));

text(lax,0.792,0.30,'Failure case', ...
    'FontName',FONT, ...
    'FontSize',14, ...
    'VerticalAlignment','middle');

text(lax,0.5,1.01, ...
    'Panels (a, d): NAC-ITJ seeds', ...
    'FontName',FONT, ...
    'FontSize',13, ...
    'HorizontalAlignment','center', ...
    'Clipping','off');

text(lax,0.5,0.53, ...
    'Panels (b, c): Model comparison', ...
    'FontName',FONT, ...
    'FontSize',13, ...
    'HorizontalAlignment','center');

drawnow;

%% 14. Export figures

NAME = 'Fig_Anisotropic_Kinetic_Failure';

exportgraphics(fig, ...
    fullfile(OUT,[NAME '.pdf']), ...
    'ContentType','vector', ...
    'BackgroundColor','white');

exportgraphics(fig, ...
    fullfile(OUT,[NAME '.png']), ...
    'Resolution',600, ...
    'BackgroundColor','white');

savefig(fig,fullfile(OUT,[NAME '.fig']));

%% 15. Numerical provenance

writetable(K,fullfile(OUT,'Figure_Kinetics_Data.csv'));

writetable(failures, ...
    fullfile(OUT,'Failure_Case.csv'));

Temporal = table( ...
    times,refArea, ...
    AREA(:,1),AREA(:,2),AREA(:,3), ...
    TJPOS(:,1),TJPOS(:,2),TJPOS(:,3), ...
    'VariableNames', ...
    {'Time','FDMArea', ...
    'Area2026','Area2027','Area2028', ...
    'UpperTJPos2026','UpperTJPos2027', ...
    'UpperTJPos2028'});

writetable(Temporal, ...
    fullfile(OUT,'Figure_Temporal_Data.csv'));

copyfile(fullfile(SRC,'E03_6_Physical.csv'), ...
    fullfile(OUT,'E03_6_Physical.csv'));

%% 16. Verification report

fid = fopen(fullfile(OUT,'Verification.txt'),'w');

assert(fid>0);

fprintf(fid,'M02.6 Kinetic failure analysis\n');

fprintf(fid,'Source: %s\n',SRC);

fprintf(fid,'Kinetic records: %d\n',height(K));

fprintf(fid,'Physical records: %d\n',height(T));

fprintf(fid,'Model-seed combinations: 9/9 PASS\n');

fprintf(fid,'Maximum slope error discrepancy: %.12e\n', ...
    maxErrorDifference);

fprintf(fid,'Incorrect-sign cases: %d\n', ...
    height(failures));

fprintf(fid,'Failure model: %s\n', ...
    char(failures.Model));

fprintf(fid,'Failure seed: %d\n',failures.Seed);

fprintf(fid,'FDM final grain area: %.12e\n', ...
    refArea(end));

fprintf(fid,'Failure final grain area: %.12e\n', ...
    AREA(end,3));

fprintf(fid,'Reference kinetic slope: %.12e\n', ...
    refSlope);

fprintf(fid,'Predicted kinetic slope: %.12e\n', ...
    failures.R2Slope);

fprintf(fid,'Original numerical data preserved.\n');

fprintf(fid,'No additional simulations performed.\n');

fclose(fid);

close(fig);

fprintf('\nOutput directory:\n%s\n',OUT);

fprintf('\n===== M02.6 COMPLETED SUCCESSFULLY =====\n');

