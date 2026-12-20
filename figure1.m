%% ============================================================
% Figure 1(b)(c)(d): SR-CPMG multi-site T1/T2 measurement
% MATLAB R2024b
%
% (b) Actual optimized sampling schedule
% (c) Illustrative spectra
% (d) Illustrative integrated signals + joint fitting
%
% Panels (c)(d) use illustrative relaxation parameters,
% NOT experimental data.
%
% Export format: EMF
%% ============================================================

clear; clc; close all;
rng(2026);

%% 1. Settings

outDir = 'Fig1_Output';

if ~exist(outDir,'dir')
    mkdir(outDir);
end

fontName = 'Arial';
fontSize = 11;

C = [
    0.10 0.43 0.78;  % blue
    0.95 0.49 0.16;  % orange
    0.23 0.65 0.36   % green
];

% Normalization mode:
% 'individual': normalize each peak separately
% 'global'    : normalize all peaks together

normMode = 'individual';

%% 2. Actual sodium lactate sampling schedule

% Tsr_ms = [ ...
%     100 129 1072 1904 6171 ...
%     8178 8920 12148 23571 41919];
Tsr_ms = [ ...
    23571 8920 1072 100 129  1904 6171 ...
      12148  41919 8178];

n_echo = [ ...
    1652 50 50 50 50  50 50 ...
      460  50 424];

TE_ms = n_echo * 2.02;

Tsr = Tsr_ms / 1000;
TE  = TE_ms / 1000;

N = numel(Tsr);
steps = 1:N;

%% 3. Illustrative signal model

% Modified illustrative relaxation parameters
% Units: seconds
%
% Peak 1: long T1, long T2
% Peak 2: medium T1, short T2
% Peak 3: short T1, relatively long T2

T1 = [13.0, 1.0, 3];
T2 = [5.5, 0.5, 1];

% Relative equilibrium signal amplitudes

S0 = [1.0, 1, 1];

K = numel(T1);

A_SR = ones(1,K);

signal = zeros(N,K);

for k = 1:K

    signal(:,k) = S0(k) .* ...
        (1 - A_SR(k).*exp(-Tsr(:)/T1(k))) .* ...
        exp(-TE(:)/T2(k));

end

% Small illustrative measurement noise

noiseLevel = 0.003;

signalNoisy = signal + noiseLevel*randn(N,K);

% Nonnegative illustrative peak areas

signalNoisy = max(signalNoisy,0);

%% Signal normalization

switch lower(normMode)

    case 'individual'

        signalNorm = signalNoisy ./ ...
            max(abs(signalNoisy),[],1);

    case 'global'

        signalNorm = signalNoisy ./ ...
            max(abs(signalNoisy(:)));

    otherwise

        error('Unknown normalization mode.');

end

%% ============================================================
% Figure 1(b): CRB-optimized sampling schedule
%% ============================================================

figB = figure('Color','w', ...
    'Position',[100 100 760 470]);

tiledlayout(2,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

nexttile;

semilogy(steps,Tsr,'-o', ...
    'Color',[0.85 0.15 0.46], ...
    'MarkerFaceColor','w', ...
    'MarkerSize',6, ...
    'LineWidth',1.8);

ylabel('T_{SR} (s)','Interpreter','tex');

title('CRB-optimized sampling schedule', ...
    'FontWeight','bold');

xlim([0.7 10.3]);
xticks(1:10);

grid off;

set(gca,'FontName',fontName, ...
    'FontSize',fontSize, ...
    'LineWidth',1, ...
    'Box','off');

nexttile;

semilogy(steps,TE,'-o', ...
    'Color',[0.10 0.32 0.85], ...
    'MarkerFaceColor','w', ...
    'MarkerSize',6, ...
    'LineWidth',1.8);

ylabel('TE (s)');
xlabel('Schedule step j');

xlim([0.7 10.3]);
xticks(1:10);

grid off;

set(gca,'FontName',fontName, ...
    'FontSize',fontSize, ...
    'LineWidth',1, ...
    'Box','off');

set(figB,'Renderer','painters');

exportgraphics(figB, ...
    fullfile(outDir,'Fig1b.emf'), ...
    'ContentType','vector');

%% ============================================================
% Figure 1(c): Spectra and peak integration
%% ============================================================

% Select representative sampling steps
%
% Step 3: short recovery
% Step 5: long recovery, short TE
% Step 6: intermediate TE
% Step 9: long TE

showSteps = [1 2  3 10];

nCols = numel(showSteps);

x = linspace(-1,1,600);

%% Illustrative multiplet structures

peakPos = {
    [-0.55 0 0.55], ...
    [0], ...
    [-0.55 0 0.55]
};

peakAmp = {
    [0.6 1 0.6], ...
    [1], ...
    [0.5 1 0.5]
};

lineWidth = [0.035 0.045 0.035];

%% Generate spectral line shapes

lineShapes = zeros(K,numel(x));

for k = 1:K

    spectrum = zeros(size(x));

    for p = 1:numel(peakPos{k})

        spectrum = spectrum + ...
            peakAmp{k}(p) .* ...
            exp(-0.5*((x-peakPos{k}(p))/ ...
            lineWidth(k)).^2);

    end

    % Normalize spectral area instead of peak height
    % Integral of each line shape = 1

    spectrum = spectrum / trapz(x,spectrum);

    lineShapes(k,:) = spectrum;

end

%% Generate spectra for all sampling steps

spectra = zeros(K,N,numel(x));

for k = 1:K

    for j = 1:N

        spectra(k,j,:) = ...
            lineShapes(k,:) * signalNoisy(j,k);

    end

end

% Use the same vertical scale for all subplots

globalYMax = max(spectra(:))*1.15;

%% Plot spectra

figC = figure('Color','w', ...
    'Position',[100 100 900 560]);

t = tiledlayout(K,nCols, ...
    'TileSpacing','compact', ...
    'Padding','compact');

for k = 1:K

    for col = 1:nCols

        j = showSteps(col);

        ax = nexttile(t,(k-1)*nCols+col);

        hold(ax,'on');

        spectrum = squeeze(spectra(k,j,:));

        plot(ax,x,spectrum, ...
            'Color',C(k,:), ...
            'LineWidth',1.6);

        % Common vertical scale

        ylim(ax,[-0.04*globalYMax globalYMax]);

        xlim(ax,[-1 1]);

        % Column labels

        if k == 1

            title(ax,sprintf('Step %d',j), ...
                'FontName',fontName, ...
                'FontSize',11, ...
                'FontWeight','normal');

        end

        % Row labels

        if col == 1

            ylabel(ax,sprintf('Peak %d',k), ...
                'Color',C(k,:), ...
                'FontName',fontName, ...
                'FontSize',11, ...
                'FontWeight','bold');

        end

        set(ax, ...
            'XTick',[], ...
            'YTick',[], ...
            'Box','on', ...
            'LineWidth',0.8, ...
            'FontName',fontName);

    end

end

title(t,'Spectra and peak integration (illustration)', ...
    'FontName',fontName, ...
    'FontSize',13, ...
    'FontWeight','bold');

set(figC,'Renderer','painters');

exportgraphics(figC, ...
    fullfile(outDir,'Fig1c.emf'), ...
    'ContentType','vector');

%% ============================================================
% Figure 1(d): Normalized integrated signals
% and joint-fitting output
%% ============================================================

figD = figure('Color','w', ...
    'Position',[100 100 900 430]);

ax = axes(figD, ...
    'Position',[0.09 0.17 0.57 0.70]);

hold(ax,'on');

markerType = {'o','o','o'};

for k = 1:K

    plot(steps,signalNorm(:,k), ...
        ['-' markerType{k}], ...
        'Color',C(k,:), ...
        'MarkerFaceColor','w', ...
        'MarkerSize',6, ...
        'LineWidth',2.0, ...
        'DisplayName',sprintf('Peak %d',k));

end

xlabel('Schedule step j');

ylabel('Normalized integrated signal');

title('Normalized integrated signals and joint fitting', ...
    'FontWeight','bold');

xlim([0.7 10.3]);
ylim([-0.05 1.15]);

xticks(1:10);

legend('Location','northwest', ...
    'Box','off', ...
    'FontSize',10);

grid off;

set(ax, ...
    'FontName',fontName, ...
    'FontSize',fontSize, ...
    'LineWidth',1, ...
    'Box','off');

%% Arrow from signal curves to fitting output

annotation(figD,'arrow', ...
    [0.69 0.75],[0.51 0.51], ...
    'Color',[0.45 0.55 0.80], ...
    'LineWidth',2);

%% Fitting output box

annotation(figD,'textbox', ...
    [0.77 0.37 0.20 0.28], ...
    'String',{'Joint fitting', ...
              '(Eq. 1)', ...
              'T_{1,k},  T_{2,k}'}, ...
    'Interpreter','tex', ...
    'FontName',fontName, ...
    'FontSize',13, ...
    'FontWeight','bold', ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','middle', ...
    'BackgroundColor',[0.95 0.95 1], ...
    'EdgeColor',[0.3 0.3 0.4], ...
    'LineWidth',1.2, ...
    'FitBoxToText','off');

set(figD,'Renderer','painters');

exportgraphics(figD, ...
    fullfile(outDir,'Fig1d.emf'), ...
    'ContentType','vector');

%% ============================================================
% Output information
%% ============================================================

fprintf('\nIllustrative relaxation parameters:\n');

disp(table((1:K)',T1(:),T2(:),S0(:), ...
    'VariableNames',{'Peak','T1_s','T2_s','S0'}));

fprintf('\nNormalization mode: %s\n',normMode);

fprintf('\nFigures saved to: %s\n',outDir);

fprintf('Fig1b.emf\n');
fprintf('Fig1c.emf\n');
fprintf('Fig1d.emf\n');