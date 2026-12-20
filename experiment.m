%% SR-CPMG: spectra, fingerprints, representative fits/residuals and schedule
% MATLAB R2020a+; requires lsqcurvefit (Optimization Toolbox).
% One entry point: raw FIDs -> fits -> spectra/residuals -> validation and panel (f).
% External functions from your existing project:
%   ReadTopspinParam, GetFIdFromBidary, readTRFile, readFile
% Keep this script in a directory on your MATLAB path.
clear; close all; clc;

% Locate bundled files relative to this script, independently of MATLAB pwd.
scriptDir = fileparts(mfilename('fullpath'));
rawDataRoot = fullfile(scriptDir,'rawdata_topspin');
helperDir = fullfile(scriptDir,'help');
assert(isfolder(rawDataRoot),'Raw-data directory not found: %s',rawDataRoot);
assert(isfolder(helperDir),'Reader-function directory not found: %s',helperDir);
addpath(helperDir);


%% 1. Reproduction settings
% 'replay' reads the phase parameters in the supplied SR_CPMG_BCD_data.mat.
% 'manual' opens the original per-peak phase adjustment for each selected sample.
phaseMode = 'replay';
samples = {'lactate','malate','mixture'};  % Set one name to process only that sample.
referenceDir = fullfile(scriptDir,'SR_CPMG_Figures');
runDir = fullfile(scriptDir,'SR_CPMG_Replay',datestr(now,'yyyymmdd_HHMMSS_FFF'));

assert(any(strcmp(phaseMode,{'replay','manual'})), 'Unknown phaseMode: %s',phaseMode);
assert(exist('lsqcurvefit','file')==2, 'Optimization Toolbox is required for lsqcurvefit.');
for sampleIndex = 1:numel(samples)
    runSampleBCD(samples{sampleIndex},rawDataRoot,referenceDir,runDir,phaseMode);
end
fprintf('SR-CPMG outputs: %s\n',runDir);

function runSampleBCD(sample_name,rawDataRoot,referenceDir,runDir,phaseMode)
baseDir = fullfile(rawDataRoot,sample_name);
switch sample_name
    case 'lactate'
        folder_starts = [5 7 9 11 13 15 17 19 21];
        peakL = {12530,[29683 29829],[36838 36963 37092 37222]};
        peakR = {12556,[29716 29865],[36850 36978 37107 37233]};
    case 'malate'
        folder_starts = [29 31 33 35 37 39 41 43 45];
        peakL = {13578,13864,[30039 30186],[34274 34406 34536]+5};
        peakR = {13599,13894,[30067 30214],[34289 34422 34553]+15};
    case 'mixture'
        folder_starts = [21 23 25 27 29 31 33 35 37];
        peakL = {12388,29626,[33959 34085 34211], ...
            [35355 35481 35602 35729],[37037 37157 37292],[37849 37974 38095 38228]};
        peakR = {12413,29663,[33991 34115 34240], ...
            [35381 35511 35645 35756],[37061 37188 37311],[37868 37999 38120 38247]};
    otherwise
        error('Unknown sample: %s',sample_name);
end
peakNames = arrayfun(@(k) sprintf('Peak %d',k),1:numel(peakL),'UniformOutput',false);
N_cycles = 10;
LB = 0.5;
cpmg_unit_ms = 2.02;
t0_idx_init = 67;
t0_idx_increment = 48;
phase_reference = 10;
apply_baseline_correction = false;
baseline_width = 50;

% Optional: change to ppm/chemical names after verifying peak assignment.

% Each repeat has the SAME 10 schedule steps.
% Figure b: all 10 spectra of one repeat. Figures c,d: mean +/- SD across 9 repeats.
repeat_for_b = 1;          % 1...9
normalize_each_repeat = true;  % normalize each repeat and peak before aggregation
% 新图：指定代表峰编号，例如[1 3]；[]按各峰成功拟合的中位T1选择最长/最短峰。
% 自动选择只按弛豫时间，不按拟合优度挑选；只有一个峰时只展示该峰。
representative_peak_indices = [];
repeat_for_fit = 1;        % 展示该次重复的实测点与独立拟合残差，不平均残差
schedule_show_values = false; % 为完整采样组合的每个点标注数值(ms)
% ppm referencing: verify O1P and SFO1 against each TopSpin acqus.
% These are the acquisition values you previously supplied for 13C.
O1P_ppm = 100.000;
SFO1_MHz = 150.9178993;
% Every row in the stacked spectra is divided by ONE shared global factor.
% Do not individually normalize spectra: peak-height differences must remain.
stack_scale_mode = 'global';
% Set to false only when 13C referencing has not been verified.
use_ppm_axis = true;
% Large gaps between separated resonances are skipped by using local pieces.
stack_half_width = 65;

% Fail before processing if a phase-cycle partner or required file is missing.
assert(isfolder(baseDir),'Sample data directory not found: %s',baseDir);
requiredDataFiles = {'ser','acqus','vdlist','vclist'};
missingDataFiles = {};
phaseFolderIds = reshape([folder_starts;folder_starts+1],1,[]);
for checkFolderId = phaseFolderIds
    for checkFileId = 1:numel(requiredDataFiles)
        checkFile = fullfile(baseDir,num2str(checkFolderId),requiredDataFiles{checkFileId});
        if ~isfile(checkFile)
            missingDataFiles{end+1} = checkFile; %#ok<SAGROW>
        end
    end
end
assert(isempty(missingDataFiles),'Incomplete raw data for %s:\n%s', ...
    sample_name,strjoin(missingDataFiles,newline));
outputDir = fullfile(runDir,sample_name);
if ~exist(outputDir,'dir'), mkdir(outputDir); end

%% 2. Read ALL nine groups, 10 measurements per group
nG = numel(folder_starts);
N = nG * N_cycles;
Tsr = nan(N,1); TE = nan(N,1); cpmgCounts = nan(N,1);
allSpec = [];
fprintf('Reading %d repeated experiments x %d steps = %d spectra...\n',nG,N_cycles,N);
for g = 1:nG
    folder = folder_starts(g);
    dataPath1 = fullfile(baseDir,num2str(folder));
    dataPath2 = fullfile(baseDir,num2str(folder+1));

    vd = readTRFile(fullfile(dataPath1,'vdlist'));
    vc = readFile(fullfile(dataPath1,'vclist'));
    vd = vd(:); vc = vc(:);
    recovery = vd(1:2:end);
    assert(numel(recovery)>=N_cycles && numel(vc)>=N_cycles, ...
        'Not enough vdlist/vclist entries in folder %d',folder);
    idx = (g-1)*N_cycles+(1:N_cycles);
    Tsr(idx) = double(recovery(1:N_cycles));
    TE(idx)  = double(vc(1:N_cycles))*cpmg_unit_ms;
    cpmgCounts(idx) = double(vc(1:N_cycles));

    f1 = fullfile(dataPath1,'ser');
    f2 = fullfile(dataPath2,'ser');
    swHz = ReadTopspinParam(f1,'SW_h');
    fidpoints = ReadTopspinParam(f1,'TD');
    [fid1,~,~] = GetFIdFromBidary(f1,fidpoints,N_cycles,2);
    [fid2,~,~] = GetFIdFromBidary(f2,fidpoints,N_cycles,2);
    sumFid = fid1+fid2;
    if isempty(allSpec)
        nFreq = size(sumFid,2);
        allSpec = complex(zeros(N,nFreq));
    else
        assert(size(sumFid,2)==nFreq,'Inconsistent number of spectral points');
    end
    dt = 1/double(swHz);
    t = (0:nFreq-1)*dt;
    window = exp(-pi*LB*t);
    for i = 1:N_cycles
        startShift = t0_idx_init+(i-1)*t0_idx_increment;
        shifted = circshift(sumFid(i,:),[0,-(startShift-1)]);
        allSpec(idx(i),:) = ifftshift(ifft(shifted.*window));
    end
end
assert(phase_reference>=1 && phase_reference<=N,'phase_reference out of range');
assert(all(Tsr>=0) && all(TE>=0),'Negative time values: check file units');
for k=1:numel(peakL)
    assert(numel(peakL{k})==numel(peakR{k}),'Mismatched boundaries');
    assert(all(peakL{k}>=1) && all(peakR{k}<=nFreq) && ...
           all(peakR{k}>=peakL{k}),'Peak boundary outside spectrum');
end
fprintf('Read complete. Tsr %.1f–%.1f ms; TE %.1f–%.1f ms\n', ...
    min(Tsr),max(Tsr),min(TE),max(TE));

%% 3. Per-peak zero- and first-order phase correction
K = numel(peakL);
xIndex = 1:nFreq;
if strcmp(phaseMode,'replay')
    phaseSource = fullfile(referenceDir,sample_name,'SR_CPMG_BCD_data.mat');
    assert(isfile(phaseSource),'Saved phase file not found: %s',phaseSource);
    saved = load(phaseSource,'ph0','ph1','pivot','sample_name','peakL','peakR','folder_starts');
    requiredFields = {'ph0','ph1','pivot','sample_name','peakL','peakR','folder_starts'};
    assert(all(isfield(saved,requiredFields)), 'Incomplete phase file: %s',phaseSource);
    assert(strcmp(saved.sample_name,sample_name) && isequal(saved.peakL,peakL) && ...
        isequal(saved.peakR,peakR) && isequal(saved.folder_starts,folder_starts), ...
        'Saved phases do not match the sample, acquisition folders or integration windows: %s',phaseSource);
    ph0 = reshape(saved.ph0,1,[]);
    ph1 = reshape(saved.ph1,1,[]);
    pivot = reshape(saved.pivot,1,[]);
else
    phaseSource = 'manual phase adjustment';
    [ph0,ph1,pivot] = manualPhasePerPeakBCD( ...
        allSpec(phase_reference,:),peakL,peakR,peakNames);
end
assert(numel(ph0)==K && numel(ph1)==K && numel(pivot)==K && ...
    all(isfinite([ph0 ph1 pivot])) && all(pivot>=1 & pivot<=nFreq), ...
    'Invalid phase parameters for %s.',sample_name);
fprintf('Phase source for %s: %s\n',sample_name,phaseSource);
fprintf('Per-peak phase corrections:\n');
for k = 1:K
    fprintf('  %-8s ph0=%8.3f deg; ph1=%10.6f deg/index; pivot=%d\n', ...
        peakNames{k}, ph0(k), ph1(k), pivot(k));
end
% 每个峰各自的相位因子（1×nFreq 复向量）
phaseFactorK = complex(zeros(K,nFreq));  %%% [MODIFIED]
for k = 1:K
    phaseFactorK(k,:) = exp(1i*pi/180*(ph0(k)+ph1(k)*(xIndex-pivot(k))));
end
%%% [MODIFIED] 不再生成全局 phased 谱；每个峰用各自因子。

%% 4. Integrate six groups (sum all components of each multiplet)
%%% [MODIFIED] 每个峰用各自的相位因子，然后再积分。
signal = zeros(N,K);
for j = 1:N
    for k = 1:K
        % 该峰区域带内的相位矫正谱
        y = real(allSpec(j,:) .* phaseFactorK(k,:));  %%% [MODIFIED]
        total = 0;
        for m = 1:numel(peakL{k})
            a = peakL{k}(m); b = peakR{k}(m);
            xx = a:b;
            if apply_baseline_correction
                baseIdx = [max(1,a-baseline_width):a-1, ...
                           b+1:min(nFreq,b+baseline_width)];
                if numel(baseIdx)>=2
                    coeff = polyfit(baseIdx,y(baseIdx),1);
                    yy = y(xx)-polyval(coeff,xx);
                else
                    yy = y(xx);
                end
            else
                yy = y(xx);
            end
            total = total + trapz(xx,yy);
        end
        signal(j,k) = total;
    end
end

%% 5. Reshape correctly: (schedule step x experimental repeat x peak)
% Raw acquisition order is group 1 steps 1:10, group 2 steps 1:10, etc.
K=numel(peakL); nG=numel(folder_starts); nStep=N_cycles;
sig3 = reshape(signal,[nStep,nG,K]);
Tsr3=reshape(Tsr,nStep,nG); TE3=reshape(TE,nStep,nG);
% Check if all 9 experiments really use the same schedule.
for g=2:nG
    dt1=max(abs(Tsr3(:,g)-Tsr3(:,1)));
    dt2=max(abs(TE3(:,g)-TE3(:,1)));
    if dt1>1e-5 || dt2>1e-5
        error(['Repeat %d has different schedule (maximum Tsr difference %.6g ms, ' ...
               'TE difference %.6g ms). Cannot group by schedule step.'],g,dt1,dt2);
    end
end
X=[Tsr3(:,1), TE3(:,1)];
counts3=reshape(cpmgCounts,nStep,nG);
assert(all(isfinite(cpmgCounts)) && all(cpmgCounts>=0) && ...
    all(abs(cpmgCounts-round(cpmgCounts))<1e-8), ...
    'vclist must contain finite nonnegative integer counts.');
assert(all(isfinite(X(:))),'Schedule contains nonfinite values.');

%% 5b. Complete acquired schedule: same two-panel style as 1-B.m
% 保持实际采集顺序，不排序、不去重；重复组合代表实际独立采集。
figSchedule=plotScheduleBCD(X,schedule_show_values);
scheduleTable=table((1:nStep)',X(:,1),counts3(:,1),X(:,2), ...
    'VariableNames',{'ScheduleStep','Tsr_ms','CPMG_count','TE_ms'});
writetable(scheduleTable,fullfile(outputDir,'Complete_sampling_schedule.csv'));
scheduleRepeatId=kron((1:nG)',ones(nStep,1));
scheduleFolder=kron(folder_starts(:),ones(nStep,1));
allScheduleTable=table(scheduleRepeatId,scheduleFolder,scheduleFolder+1, ...
    repmat((1:nStep)',nG,1),Tsr,cpmgCounts,TE, ...
    'VariableNames',{'Repeat','Phase1Folder','Phase2Folder', ...
    'ScheduleStep','Tsr_ms','CPMG_count','TE_ms'});
writetable(allScheduleTable,fullfile(outputDir,'Sampling_schedule_all_repeats.csv'));
disp(scheduleTable);
writeFigureBCD(figSchedule,fullfile(outputDir,'Fig_complete_sampling_schedule'));

%% 6. Fit each repetition independently; average residuals across repeats
% Four parameters: [S0, DeltaT, T2, A_SR], with T1=T2+DeltaT.
% Fit RAW integrals; normalization below is only for display.
A_bounds = [0.95, 1.05];

model=@(p,X) p(1).*(1-p(4).*exp(-X(:,1)./(p(2)+p(3)))).*exp(-X(:,2)./p(3));
fit3=nan(nStep,nG,K); residual3=nan(nStep,nG,K);
T1fit=nan(nG,K); T2fit=nan(nG,K); R2=nan(nG,K);
S0fit=nan(nG,K); DeltaTfit=nan(nG,K); Afit=nan(nG,K);
fitExitflag=nan(nG,K);
opt=optimoptions('lsqcurvefit','Display','off', ...
    'MaxIterations',2000,'MaxFunctionEvaluations',10000);
for g=1:nG
    for k=1:K
        y=sig3(:,g,k); y=y(:); amp=max(abs(y));
        if amp<=0 || any(~isfinite(y))
            warning('Repeat %d peak %d contains invalid intensities',g,k);continue;
        end
        p0=[max(max(y),eps)*1.2,2000,1500,1];
        lo=[0,0,10,A_bounds(1)]; hi=[Inf,20000,20000,A_bounds(2)];
        try
            [p,~,~,exitflag]=lsqcurvefit(model,p0,X,y,lo,hi,opt);
            fitExitflag(g,k)=exitflag;
            if exitflag<=0
                warning('Repeat %d peak %d fit did not converge (exitflag=%d).',g,k,exitflag);
                continue;
            end
            fit3(:,g,k)=model(p,X);
            residual3(:,g,k)=y-fit3(:,g,k);
            T1fit(g,k)=p(2)+p(3);T2fit(g,k)=p(3);
            S0fit(g,k)=p(1); DeltaTfit(g,k)=p(2); Afit(g,k)=p(4);
            R2(g,k)=1-sum(residual3(:,g,k).^2)/max(sum((y-mean(y)).^2),eps);
        catch ME
            warning('Repeat %d peak %d fit: %s',g,k,ME.message);
        end
    end
end
% Per-repeat normalization removes scanner-scale / sample gain offsets.
scales=squeeze(max(abs(sig3),[],1)); % nG x K
scales(scales==0)=1;
normSig3=nan(nStep,nG,K);
normFit3=nan(nStep,nG,K);
normRes3=nan(nStep,nG,K);
for g=1:nG
    for k=1:K
        div=1;
        if normalize_each_repeat,div=scales(g,k);end
        normSig3(:,g,k)=sig3(:,g,k)/div;
        normFit3(:,g,k)=fit3(:,g,k)/div;
        normRes3(:,g,k)=residual3(:,g,k)/div;
    end
end
meanSig=squeeze(mean(normSig3,2));
sdSig=squeeze(std(normSig3,0,2));
meanFit=squeeze(mean(normFit3,2));
meanRes=squeeze(mean(normRes3,2));
sdRes=squeeze(std(normRes3,0,2));

%% 6b. Representative peaks: data/prediction above, signed residual below
assert(isscalar(repeat_for_fit) && repeat_for_fit==fix(repeat_for_fit) && ...
    repeat_for_fit>=1 && repeat_for_fit<=nG,'repeat_for_fit out of range');
if isempty(representative_peak_indices)
    medianT1=median(T1fit,1,'omitnan');
    % 显式reshape避免单峰/单重复下的维度扩展。
    eligible=find(isfinite(medianT1) & ...
        reshape(all(isfinite(fit3(:,repeat_for_fit,:)),1),1,K));
    assert(~isempty(eligible),'No converged representative fits in the requested repeat.');
    [~,longIdx]=max(medianT1(eligible));
    [~,shortIdx]=min(medianT1(eligible));
    representative_peak_indices=unique(eligible([longIdx shortIdx]),'stable');
end
assert(isvector(representative_peak_indices) && ...
    all(isfinite(representative_peak_indices)) && ...
    all(representative_peak_indices==fix(representative_peak_indices)) && ...
    all(representative_peak_indices>=1 & representative_peak_indices<=K), ...
    'representative_peak_indices must contain valid peak indices.');
representative_peak_indices=unique(representative_peak_indices(:)','stable');
figRepresentative=plotRepresentativeBCD(representative_peak_indices,repeat_for_fit, ...
    peakNames,normSig3,normFit3,normRes3,T1fit,T2fit,R2,normalize_each_repeat);
writeFigureBCD(figRepresentative,fullfile(outputDir,'Fig_representative_fits_residuals'));

% 输出每个峰、每次重复、每一步的数值，便于追溯，不从图像反推结果。
dataRepeat=repmat(kron((1:nG)',ones(nStep,1)),K,1);
dataPeak=kron((1:K)',ones(nStep*nG,1));
dataStep=repmat((1:nStep)',nG*K,1);
fitPointTable=table(dataRepeat,dataPeak,dataStep,repmat(Tsr,K,1), ...
    repmat(TE,K,1),sig3(:),fit3(:),residual3(:), ...
    normSig3(:),normFit3(:),normRes3(:), ...
    'VariableNames',{'Repeat','PeakID','ScheduleStep','Tsr_ms','TE_ms', ...
    'Measured_integral','Fitted_integral','Residual_integral', ...
    'Display_measured','Display_fitted','Display_residual'});
writetable(fitPointTable,fullfile(outputDir,'Fitting_and_residuals_all_points.csv'));

%% 7. One chosen repetition (all 10 steps) for panel b
assert(repeat_for_b>=1 && repeat_for_b<=nG,'repeat_for_b is out of range');
idxB=(repeat_for_b-1)*nStep+(1:nStep);

%% 7b. Manuscript panel (c): 10 stacked spectra with ppm axes and breaks
% The script's historical figB corresponds to manuscript Fig. 3/4(c).
% Each peak's phase correction is retained. Spectral regions are juxtaposed;
% missing chemical-shift regions are explicitly indicated by // symbols.
% IMPORTANT: O1P_ppm, SFO1_MHz and SW_h must match TopSpin acqus.
colorInk=[0.18 0.22 0.28];
assert(strcmpi(stack_scale_mode,'global'), ...
    'Stacked spectra must use a shared global scale.');
win=zeros(K,2);
for k=1:K
    win(k,:)=[max(1,min(peakL{k})-stack_half_width), ...
              min(nFreq,max(peakR{k})+stack_half_width)];
end
plotRanges=cell(1,K);
segmentX=cell(1,K);
tickPositions=[]; tickLabels={}; breakPositions=[];
xOffset=0; gapWidth=35;
for k=1:K
    rg=win(k,1):win(k,2);
    plotRanges{k}=rg;
    segmentX{k}=xOffset+(0:numel(rg)-1);
    % if use_ppm_axis
    %     % The processed spectrum is index-ascending, chemical shift descending.
    %     % Formula assumes the center FFT point is at the transmitter offset.
    %     ppm = O1P_ppm+(nFreq/2-(rg-1))*double(swHz)/(SFO1_MHz*nFreq);
    %     % Only show integer ppm ticks actually inside each spectral segment.
    %     ppmInts = ceil(min(ppm)):floor(max(ppm));
    %     for q=1:numel(ppmInts)
    %         [~,u] = min(abs(ppm-ppmInts(q)));
    %         tickPositions(end+1)=segmentX{k}(u); %#ok<AGROW>
    %         tickLabels{end+1}=sprintf('%d',ppmInts(q)); %#ok<AGROW>
    %     end
    % end
    if use_ppm_axis
        % The processed spectrum is index-ascending, chemical shift descending.
        % Formula assumes the center FFT point is at the transmitter offset.
        ppm = O1P_ppm+(nFreq/2-(rg-1))*double(swHz)/(SFO1_MHz*nFreq);
        % Show ONLY one tick at the center of this peak (midpoint of all
        % multiplet intervals), instead of integer-ppm ticks.
        lo=min(peakL{k}); hi=max(peakR{k});
        centerIdx=(lo+hi)/2;
        [~,u]=min(abs(rg-centerIdx));      % nearest displayed index to center
        tickPositions(end+1)=segmentX{k}(u); %#ok<AGROW>
        ppmCenter=interp1(rg,ppm,centerIdx,'linear','extrap');
        tickLabels{end+1}=sprintf('%.1f',ppmCenter); %#ok<AGROW>
    end
    if k<K
        breakPositions(end+1)=segmentX{k}(end)+gapWidth/2; %#ok<AGROW>
    end
    xOffset=segmentX{k}(end)+gapWidth;
end
stackPieces=cell(nStep,K);
globalMax=0;
for ii=1:nStep
    r=idxB(ii);
    for k=1:K
        rg=plotRanges{k};
        y=real(allSpec(r,rg).*phaseFactorK(k,rg));
        stackPieces{ii,k}=y;
        globalMax=max(globalMax,max(abs(y)));
    end
end
if globalMax==0,globalMax=1;end
figB=figure('Color','w','Position',[80 80 1450 670], ...
    'Name','Manuscript (c): stacked 13C spectra, ppm axis');
ax=axes(figB,'Position',[0.075 0.155 0.89 0.75]); hold(ax,'on');
spacing=1.16;
for ii=1:nStep
    base=(ii-1)*spacing;
    for k=1:K
        yy=stackPieces{ii,k}/globalMax;
        plot(ax,segmentX{k}, yy+base,'Color',colorInk, ...
            'LineWidth',1.0,'HandleVisibility','off');
    end
end
maxX=segmentX{end}(end);
xlim(ax,[-12 maxX+60]);
ylim(ax,[-0.75 (nStep-1)*spacing+1.4]);
for ii=1:nStep
    text(ax,maxX+12,(ii-1)*spacing,sprintf('%d',ii), ...
        'FontName','Arial','FontSize',11,'Color',colorInk, ...
        'VerticalAlignment','middle');
end
% Show peak identities in the upper margin, not as replacement x tick labels.
% for k=1:K
%     text(ax,mean(segmentX{k}),(nStep-1)*spacing+0.96,peakNames{k}, ...
%         'HorizontalAlignment','center','FontName','Arial','FontSize',12, ...
%         'FontWeight','bold','Color',[0.08 0.22 0.48]);
% end
% Explicit broken-axis marks in every gap, above the bottom x-axis.
for q=1:numel(breakPositions)
    xc=breakPositions(q);
    for dx=[-4 4]
        plot(ax,[xc+dx-4 xc+dx+2],[-0.56 -0.32], ...
            'k-','LineWidth',1.15,'HandleVisibility','off');
    end
end
if use_ppm_axis
    % Sort tick positions and keep labels aligned
    [tickPositions, idx] = sort(tickPositions);
    tickLabels = tickLabels(idx);
    
    % Remove duplicate positions
    [tickPositions, idx] = unique(tickPositions,'stable');
    tickLabels = tickLabels(idx);
    
    set(ax,'XTick',tickPositions,'XTickLabel',tickLabels);
    xlabel(ax,'Chemical shift, \delta (ppm)','Interpreter','tex');
else
    set(ax,'XTick',[]);xlabel(ax,'Selected spectral regions');
end
ylabel(ax,'Schedule step (stacked spectra)');
set(ax,'YTick',[],'FontName','Arial','FontSize',11, ...
    'LineWidth',0.9,'TickDir','out','Box','off');
% Warning: peak positions and relative peak heights are meaningful only
% if TopSpin metadata was verified and every displayed row uses the same scale.

%% 8. Manuscript panel (d): measured mean +/- SD and fitted predictions
% Fit is performed per repeat on RAW data. Predictions are averaged only
% AFTER the same repeat-wise/peak-wise display normalization.
colors = lines(K);
steps=(1:nStep)';
figC=figure('Color','w','Position',[140 120 1100 540], ...
    'Name','Manuscript (d): measured vs model prediction');
ax=axes(figC,'Position',[0.10 0.16 0.73 0.77]);hold(ax,'on');
for k=1:K
    c=colors(k,:);
    % Thin model lines are visual guides over discrete schedule positions.
    plot(ax,steps,meanFit(:,k),'-','Color',c,'LineWidth',1.8, ...
         'HandleVisibility','off');
    % Nine repeats: measured mean with SD; NO connecting measurement lines.
    errorbar(ax,steps,meanSig(:,k),sdSig(:,k),'o', ...
        'LineStyle','none','Color',c,'MarkerEdgeColor',c, ...
        'MarkerFaceColor','w','MarkerSize',6.5,'CapSize',5, ...
        'LineWidth',1.25,'DisplayName',peakNames{k});
end
xlabel(ax,'Schedule step j');
ylabel(ax,'Normalized integrated signal');
set(ax,'XTick',steps,'XLim',[0.65 nStep+0.35], ...
    'FontName','Arial','FontSize',12,'LineWidth',0.9,'Box','off','TickDir','in');
legend(ax,'Location','eastoutside','Box','off','FontSize',20);
yLimits=ylim(ax);ylim(ax,[min(-0.035,yLimits(1)) max(1.08,yLimits(2))]);
% Explicit mark semantics, without claiming continuous relaxation-time axis.
% text(ax,0.02,0.97,'Open circles: measured mean \pm SD (n = 9)', ...
%     'Units','normalized','FontSize',10.5,'VerticalAlignment','top', ...
%     'Interpreter','tex','Color',[0.25 0.25 0.25]);
% text(ax,0.02,0.90,'Solid lines: mean fitted predictions (visual guide)', ...
%     'Units','normalized','FontSize',10.5,'VerticalAlignment','top', ...
%     'Color',[0.25 0.25 0.25]);

%% 9. Manuscript panel (e): signed residual, mean +/- SD (n = 9)
figD=figure('Color','w','Position',[170 140 1100 540], ...
    'Name','Manuscript (e): signed residuals and SD');
ax=axes(figD,'Position',[0.10 0.16 0.73 0.77]);hold(ax,'on');
yline(ax,0,'-','Color',[0.25 0.25 0.25], ...
    'LineWidth',1.15,'HandleVisibility','off');
for k=1:K
    c=colors(k,:);
    % In dense six-peak plot, use much lighter SD envelopes.
    if K>=5, alphaSD=0.075; else, alphaSD=0.11; end
    shadeBandBCD(steps,meanRes(:,k),sdRes(:,k),c,alphaSD);
    plot(ax,steps,meanRes(:,k),'-','Color',c, ...
        'LineWidth',1.8,'MarkerSize',3.8, ...
        'MarkerFaceColor','w','DisplayName',peakNames{k});
end
xlabel(ax,'Schedule step j');
ylabel(ax,'Normalized residual (measured - fitted)');
legend(ax,'Location','eastoutside','Box','off','FontSize',11);
set(ax,'XTick',steps,'XLim',[0.65 nStep+0.35], ...
    'FontName','Arial','FontSize',12,'LineWidth',0.9, ...
    'Box','off','TickDir','in');
% text(ax,0.02,0.97,'Solid lines: mean residual; shading: \pm SD (n = 9)', ...
%     'Units','normalized','FontSize',10.5,'VerticalAlignment','top', ...
%     'Interpreter','tex','Color',[0.25 0.25 0.25]);

%% 10. Export the plots and both per-repeat and summary measurements
writeFigureBCD(figB,fullfile(outputDir,'Fig_b_stacked_spectra'));
writeFigureBCD(figC,fullfile(outputDir,'Fig_c_fingerprints_mean_SD'));
writeFigureBCD(figD,fullfile(outputDir,'Fig_d_residuals_mean_SD'));
peakId=repmat((1:K)',nG,1);
repeatId=kron((1:nG)',ones(K,1));
peakName=repmat(peakNames(:),nG,1);
sampleColumn=repmat({sample_name},nG*K,1);
T=table(sampleColumn,repeatId,peakId,peakName,reshape(T1fit',[],1), ...
    reshape(T2fit',[],1),reshape(Afit',[],1),reshape(S0fit',[],1), ...
    reshape(DeltaTfit',[],1),reshape(R2',[],1),reshape(fitExitflag',[],1), ...
    'VariableNames',{'Sample','Repeat','PeakID','PeakName','T1_ms','T2_ms', ...
    'A','S0','DeltaT_ms','R_squared','Fit_exitflag'});
disp(T);
writetable(T,fullfile(outputDir,'SR_CPMG_fitted_params_each_repeat.csv'));
%%% [MODIFIED] ph0/ph1/pivot 现在是 1×K 数组，phaseFactorK 也一起保存。
save(fullfile(outputDir,'SR_CPMG_BCD_data.mat'), ...
    'folder_starts','Tsr3','TE3','sig3','fit3','residual3', ...
    'normSig3','normFit3','normRes3','meanSig','sdSig','meanFit','meanRes','sdRes', ...
    'T1fit','T2fit','S0fit','DeltaTfit','Afit','A_bounds','sample_name', ...
    'R2','ph0','ph1','pivot','phaseFactorK','phaseSource','phaseMode', ...
    'idxB','peakL','peakR','peakNames','counts3','cpmg_unit_ms', ...
    'representative_peak_indices','repeat_for_fit','fitExitflag', ...
    'normalize_each_repeat','scales','scheduleTable','allScheduleTable', ...
    'O1P_ppm','SFO1_MHz','stack_scale_mode','use_ppm_axis', ...
    'apply_baseline_correction','baseline_width','LB','baseDir');
writeNotesBCD(outputDir,representative_peak_indices,repeat_for_fit,nG, ...
    normalize_each_repeat,cpmg_unit_ms);
fprintf('Saved vector PDF, PNG, MATLAB FIG and fitting data in: %s\n',outputDir);

%% 11. Statistics and panel (f) from this run's fitted results
% Use the in-memory table exported above: no file picker and no second fitting.
validationSummary = exportValidationBCD(T,outputDir, ...
    fullfile(outputDir,'SR_CPMG_fitted_params_each_repeat.csv'));
save(fullfile(outputDir,'SR_CPMG_BCD_data.mat'),'validationSummary','-append');
if strcmp(phaseMode,'replay')
    savedFitFile = fullfile(referenceDir,sample_name,'SR_CPMG_fitted_params_each_repeat.csv');
    comparePublishedFitsBCD(T,savedFitFile,outputDir,sample_name);
    close all;
end
end

%% Local functions
function comparePublishedFitsBCD(fitted,publishedPath,outputDir,sampleName)
    assert(isfile(publishedPath),'Saved fit CSV not found: %s',publishedPath);
    published = readtable(publishedPath);
    fitted = sortrows(fitted,{'Repeat','PeakID'});
    published = sortrows(published,{'Repeat','PeakID'});
    assert(isequal(fitted{:,{'Repeat','PeakID'}},published{:,{'Repeat','PeakID'}}), ...
        'Saved and replayed fit row identifiers differ for %s.',sampleName);
    comparison = table(fitted.Repeat,fitted.PeakID,published.T1_ms,fitted.T1_ms, ...
        fitted.T1_ms-published.T1_ms,published.T2_ms,fitted.T2_ms,fitted.T2_ms-published.T2_ms, ...
        'VariableNames',{'Repeat','PeakID','SavedT1_ms','ReplayT1_ms','DeltaT1_ms', ...
        'SavedT2_ms','ReplayT2_ms','DeltaT2_ms'});
    writetable(comparison,fullfile(outputDir,'replay_comparison.csv'));
    errors = [comparison.DeltaT1_ms;comparison.DeltaT2_ms];
    fprintf('%s: maximum absolute T1/T2 difference from saved fits = %.6g ms.\n', ...
        sampleName,max(abs(errors)));
    if any(~isfinite(errors) | abs(errors)>0.05)
        warning('Replay differs from saved fits for %s. See replay_comparison.csv.',sampleName);
    end
end

function shadeBandBCD(x,mu,sd,c,a)
    x=x(:)'; mu=mu(:)'; sd=sd(:)';
    fill([x fliplr(x)],[mu-sd fliplr(mu+sd)],c, ...
        'FaceAlpha',a,'EdgeColor','none','HandleVisibility','off');
end


function writeFigureBCD(fig,fileBase)
    % Export figures: PNG + vector PDF + SVG + FIG
    % Compatible with MATLAB R2024b and older versions

    set(fig,'Color','w','InvertHardcopy','off');

    % Hide axes toolbars before exporting
    ax = findall(fig,'Type','axes');
    for k = 1:numel(ax)
        try
            ax(k).Toolbar.Visible = 'off';
        catch
        end
    end

    % Use vector renderer
    set(fig,'Renderer','painters');

    % 1. High-resolution PNG
    exportgraphics(fig,[fileBase '.png'], ...
        'Resolution',600, ...
        'BackgroundColor','white');

    % 2. Vector PDF (recommended for Overleaf)
    exportgraphics(fig,[fileBase '.pdf'], ...
        'ContentType','vector', ...
        'BackgroundColor','white');

    % 3. Vector SVG
    % Use print instead of exportgraphics
    try
        print(fig,[fileBase '.svg'], ...
            '-dsvg','-painters');
    catch ME
        warning('SVG export failed: %s',ME.message);
    end

    % 4. Editable MATLAB figure
    savefig(fig,[fileBase '.fig']);

    fprintf('Saved: %s\n',fileBase);
end

function fig=plotScheduleBCD(X,showValues)
% 和1-B.m一致：蓝紫线、红色实心圆点、上下两幅、仅水平浅网格。
    steps=(1:size(X,1))'; n=numel(steps);
    lineColor=[0.36 0.32 0.65]; markerColor=[0.85 0.33 0.30];
    fig=figure('Name','Complete acquired sampling schedule','Color','w', ...
        'Position',[200 160 1000 700]);
    tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');
    labels={'Recovery time T_{SR} (ms)','Echo time TE (ms)'};
    for j=1:2
        ax=nexttile;
        plot(ax,steps,X(:,j),'-o','LineWidth',2.4,'Color',lineColor, ...
            'MarkerFaceColor',markerColor,'MarkerEdgeColor',markerColor,'MarkerSize',6);
        top=max(max(X(:,j)),1);
        set(ax,'FontName','Arial','FontSize',12,'Box','off','TickDir','in', ...
            'LineWidth',.9,'XLim',[.55 n+.45],'XTick',steps, ...
            'YLim',[0 top*1.28],'XGrid','off','YGrid','on', ...
            'GridColor',[.85 .85 .85],'GridAlpha',.5);
        ax.YAxis.Exponent=0;
        ylabel(ax,labels{j});
        if j==1, title(ax,'Complete sampling schedule','FontWeight','normal');
        else, xlabel(ax,'Schedule step'); end
        if showValues
            for i=1:n
                text(ax,steps(i),X(i,j)+top*.045,sprintf('%.2f',X(i,j)), ...
                    'HorizontalAlignment','center','VerticalAlignment','bottom', ...
                    'FontName','Arial','FontSize',9,'Color',[.25 .25 .25]);
            end
        end
    end
end

function fig=plotRepresentativeBCD(peaks,rep,names,measured,predicted,residual, ...
        t1,t2,r2,normalized)
% 横轴是实际采样序号，点之间的虚线仅引导视线，不表示连续恢复曲线。
    n=size(measured,1); steps=(1:n)'; nCol=numel(peaks);
    fig=figure('Name','Representative peak fits and residuals','Color','w', ...
        'Position',[120 100 max(680,520*nCol) 700]);
    tiledlayout(fig,2,nCol,'TileSpacing','compact','Padding','compact');
    palette=[0 .447 .698;.835 .369 0;0 .62 .45;.55 .34 .65];
    chosen=residual(:,rep,peaks);
    assert(all(isfinite(chosen(:))), ...
        'A selected fit failed; inspect Fit_exitflag or choose another repeat/peak.');
    residualLimit=max(abs(chosen(:)));
    residualLimit=max(1.25*residualLimit,1e-6);
    for j=1:nCol
        k=peaks(j); c=palette(1+mod(j-1,size(palette,1)),:);
        y=measured(:,rep,k); yh=predicted(:,rep,k); e=residual(:,rep,k);
        ax=nexttile(j); hold(ax,'on');
        plot(ax,steps,y,'o','Color',c,'MarkerFaceColor','w', ...
            'MarkerSize',6,'LineWidth',1.5,'DisplayName','Measured');
        plot(ax,steps,yh,'-','Color',c,'LineWidth',1.7, ...
            'DisplayName','Model prediction');
        title(ax,{sprintf('(%s) %s | repeat %d',char('a'+j-1),names{k},rep); ...
            sprintf('T_1 = %.1f ms, T_2 = %.1f ms; R^2 = %.3f', ...
            t1(rep,k),t2(rep,k),r2(rep,k))},'FontWeight','normal');
        if normalized, ylabel(ax,'Normalized integrated signal');
        else, ylabel(ax,'Integrated signal (a.u.)'); end
        lo=min([0;y;yh]); hi=max([y;yh]); span=max(hi-lo,eps);
        ylim(ax,[lo-.1*span hi+.18*span]);
        legend(ax,'Location','best','Box','off','FontSize',10);
        styleFitAxesBCD(ax,steps);
        ax=nexttile(nCol+j); hold(ax,'on');
        yline(ax,0,'-','Color',[.45 .45 .45],'LineWidth',1);
        stem(ax,steps,e,'Color',c,'Marker','o','MarkerFaceColor',c, ...
            'MarkerSize',4,'LineWidth',1.2,'BaseValue',0);
        ylim(ax,[-residualLimit residualLimit]);
        xlabel(ax,'Schedule step');
        if normalized, ylabel(ax,'Normalized residual (measured - fitted)');
        else, ylabel(ax,'Residual (measured - fitted, a.u.)'); end
        title(ax,sprintf('(%s) Signed residual | %s',char('a'+nCol+j-1),names{k}), ...
            'FontWeight','normal');
        styleFitAxesBCD(ax,steps);
    end
end

function styleFitAxesBCD(ax,steps)
    set(ax,'FontName','Arial','FontSize',11,'LineWidth',.9,'Box','off', ...
        'TickDir','in','XLim',[.6 numel(steps)+.4],'XTick',steps, ...
        'XGrid','off','YGrid','on','GridAlpha',.12);
end

function writeNotesBCD(out,peaks,rep,nRep,normalized,unitMs)
    fid=fopen(fullfile(out,'Figure_notes.txt'),'w','n','UTF-8');
    assert(fid>=0,'Cannot create figure notes.');
    cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
    fprintf(fid,'代表峰编号：%s；展示第%d次完整重复实验（共%d次）。\n', ...
        mat2str(peaks),rep,nRep);
    fprintf(fid,['拟合图：圆点为实测积分，虚线为同一次实验独立拟合的模型预测；' ...
        '横轴为采样序号，连接线仅引导视线。\n']);
    fprintf(fid,['残差=实测-拟合，保留符号；图中未平均不同重复的残差。' ...
        '残差面板采用共同的对称纵轴。R²不是独立验证准确度的指标。\n']);
    if normalized
        fprintf(fid,['展示时实测、预测和残差均除以该峰该次重复的最大绝对实测积分；' ...
            '模型拟合在原始积分上进行，未对每条曲线分别归一化。\n']);
    else
        fprintf(fid,'拟合图及残差均采用原始积分单位。\n');
    end
    fprintf(fid,['堆叠谱采用所有谱图共享的强度缩放，不能将每行视为单独归一化；' ...
        '谱区之间用//表示省略的化学位移区间；ppm参考需核对TopSpin acqus。\n']);
    fprintf(fid,['主文(d)圆点=9次实测归一化积分均值±SD；虚线=9次拟合预测均值；' ...
        '连线仅引导阅读，采样序号不是连续时间。\n']);
    fprintf(fid,['主文(e)实线=九次有符号残差均值，阴影=±SD，虚线=零参考线。\n']);
    fprintf(fid,['完整采样图沿用1-B.m的上下双面板样式；参数来自实际vdlist/vclist，' ...
        '保持顺序与重复点。TE=CPMG_count×%.8g ms。\n'],unitMs);
    fprintf(fid,['Complete_sampling_schedule.csv为一轮完整参数；' ...
        'Sampling_schedule_all_repeats.csv包含每轮及对应的两相位循环文件夹。\n']);
    fprintf(fid,['Fitting_and_residuals_all_points.csv包含所有峰/重复/采样点的原始值、预测、' ...
        '残差及作图值。拟合A的范围为0.95--1.05，并约束T1>=T2；该图不单独验证这些假设。\n']);
end
%%% [MODIFIED] 逐峰相位矫正（不使用嵌套函数，refresh 改为独立局部函数）
function [ph0,ph1,pivot]=manualPhasePerPeakBCD(spec,peakL,peakR,peakNames)
% 对每个峰单独完成 (1) 点击 pivot (2) 调零阶/一阶相位并确认。
% 返回 ph0, ph1, pivot 均为 1×K 数值向量。
    n=numel(spec);
    K=numel(peakL);
    ph0=zeros(1,K); ph1=zeros(1,K); pivot=zeros(1,K);

    for k=1:K
        % ---- 步骤 1：为第 k 个峰选择 pivot ----
        f=figure('Name',sprintf('Pivot for %s',peakNames{k}),'Color','w');
        plot(abs(spec)); grid on; set(gca,'XDir','reverse');
        hold on;
        for m=1:numel(peakL{k})
            xline(peakL{k}(m),'g-','LineWidth',0.8);
            xline(peakR{k}(m),'r-','LineWidth',0.8);
        end
        title(sprintf('Click one peak center for %s, then press Enter', ...
            peakNames{k}),'Interpreter','none');
        [pivot(k),~]=ginput(1);
        if isempty(pivot(k))
            pivot(k)=round(mean([peakL{k}(:);peakR{k}(:)]));
        end
        pivot(k)=max(1,min(n,round(pivot(k))));
        close(f);

        % ---- 步骤 2：调相位并确认 ----
        x=(1:n)-pivot(k);
        f=figure('Name',sprintf('Phase for %s: confirm to continue',peakNames{k}), ...
                 'Color','w','Position',[150 150 1000 580]);
        ax=axes('Parent',f,'Position',[0.08 0.34 0.88 0.60]);
        h=plot(ax,real(spec),'k'); grid(ax,'on'); set(ax,'XDir','reverse');
        hold(ax,'on');
        for m=1:numel(peakL{k})
            xline(ax,peakL{k}(m),'g-','LineWidth',0.8);
            xline(ax,peakR{k}(m),'r-','LineWidth',0.8);
        end
        title(ax,sprintf('Phase correction for %s (only this peak)', ...
            peakNames{k}),'Interpreter','none');
        s0=uicontrol(f,'Style','slider','Units','normalized', ...
            'Position',[0.15 0.23 0.7 0.04],'Min',-360,'Max',360,'Value',0);
        s1=uicontrol(f,'Style','slider','Units','normalized', ...
            'Position',[0.15 0.15 0.7 0.04],'Min',-0.1,'Max',0.1,'Value',0);
        t0=uicontrol(f,'Style','text','Units','normalized', ...
            'Position',[0.15 0.27 0.7 0.035],'String','ph0: 0 deg');
        t1=uicontrol(f,'Style','text','Units','normalized', ...
            'Position',[0.15 0.19 0.7 0.035],'String','ph1: 0 deg/index');

        % 把回调需要的句柄/数据挂到 figure 上，交给独立局部函数处理
        setappdata(f,'spec',spec);
        setappdata(f,'x',x);
        setappdata(f,'h',h);
        setappdata(f,'s0',s0);
        setappdata(f,'s1',s1);
        setappdata(f,'t0',t0);
        setappdata(f,'t1',t1);

        s0.Callback=@(~,~)refreshPhasePreviewBCD(f);
        s1.Callback=@(~,~)refreshPhasePreviewBCD(f);
        uicontrol(f,'Style','pushbutton','Units','normalized', ...
            'Position',[0.43 0.035 0.14 0.07], ...
            'String','Confirm','Callback',@(~,~)uiresume(f));

        uiwait(f);
        if ~ishandle(f)
            error('Phase tool window closed before confirmation (peak %d)',k);
        end
        ph0(k)=s0.Value; ph1(k)=s1.Value;
        close(f);
    end
end

%%% [MODIFIED] 独立的局部函数（不再嵌套），供上面的 slider 回调使用
function refreshPhasePreviewBCD(f)
    spec = getappdata(f,'spec');
    x    = getappdata(f,'x');
    h    = getappdata(f,'h');
    s0   = getappdata(f,'s0');
    s1   = getappdata(f,'s1');
    t0   = getappdata(f,'t0');
    t1   = getappdata(f,'t1');
    p0 = s0.Value; p1 = s1.Value;
    h.YData = real(spec.*exp(1i*pi/180*(p0+p1*x)));
    t0.String = sprintf('ph0: %.3f deg',p0);
    t1.String = sprintf('ph1: %.6f deg/index',p1);
    drawnow limitrate;
end

function summaryTable = exportValidationBCD(fitTable,parentDir,fit_csv)
% The input is the exact fit table created by this experiment.m run.
[data,trueVals,peakLabels,sample_name,fitTable] = prepareValidationFitsBCD(fitTable);
numPeaks = size(data,2)/2;
nRep = size(data,1);
T1_true = trueVals(1:2:end); % independent IR references
T2_true = trueVals(2:2:end); % independent CPMG references
T1_data = data(:,1:2:end);
T2_data = data(:,2:2:end);
outputDir = fullfile(parentDir,'Validation_from_fits');
if ~isfolder(outputDir), mkdir(outputDir); end
fprintf('Validation sample: %s; source export: %s\n',sample_name,fit_csv);

%% ===================== 2. Statistics =====================
T1_mean = mean(T1_data,1);
T2_mean = mean(T2_data,1);

T1_sd = std(T1_data,0,1);
T2_sd = std(T2_data,0,1);

E1 = 100*(T1_data-T1_true)./T1_true;
E2 = 100*(T2_data-T2_true)./T2_true;

bias1 = mean(E1,1);
bias2 = mean(E2,1);

sd1 = std(E1,0,1);
sd2 = std(E2,0,1);

rmse1 = sqrt(mean(E1.^2,1));
rmse2 = sqrt(mean(E2.^2,1));

cv1 = 100*T1_sd./T1_mean;
cv2 = 100*T2_sd./T2_mean;

fprintf('========== Statistics ==========\n');
fprintf('%-5s %-5s %10s %10s %10s %10s %10s\n', ...
    'Peak','Para','Mean(ms)','SD(ms)','Bias(%)','SD(%)','RMSE(%)');
for k=1:numPeaks
    fprintf('P%-4d T1    %10.1f %10.1f %10.2f %10.2f %10.2f\n', ...
        k,T1_mean(k),T1_sd(k),bias1(k),sd1(k),rmse1(k));
    fprintf('P%-4d T2    %10.1f %10.1f %10.2f %10.2f %10.2f\n', ...
        k,T2_mean(k),T2_sd(k),bias2(k),sd2(k),rmse2(k));
end
fprintf('================================\n');

%% ===================== 3. Plot settings =====================
c1   = [0.18 0.43 0.72];   % T1
c2   = [0.85 0.38 0.25];   % T2
cRef = [0.40 0.40 0.40];

% Derive windows from the loaded sample and complete mean +/- SD intervals.
% Merge overlapping windows to avoid NaN coordinates or clipped error bars.
T1_windows = agreement_windows(T1_true,T1_mean,T1_sd);
T2_windows = agreement_windows(T2_true,T2_mean,T2_sd);
gapFrac = 0.03;

%% ===================== 4. Main figure =====================
fig = figure('Color','w','Position',[80 120 1550 500]);

% ---------- (a) T1 agreement with broken axis ----------
ax1 = subplot(1,3,1);
hold(ax1,'on'); box(ax1,'off');
plot_broken_agreement(ax1, T1_true, T1_mean, T1_sd, peakLabels, ...
    T1_windows, gapFrac, c1, cRef, ...
    'Reference T_1 (ms)', 'SR-CPMG T_1 (ms)', '(a) T_1 agreement');

% ---------- (b) T2 agreement with broken axis ----------
ax2 = subplot(1,3,2);
hold(ax2,'on'); box(ax2,'off');
plot_broken_agreement(ax2, T2_true, T2_mean, T2_sd, peakLabels, ...
    T2_windows, gapFrac, c2, cRef, ...
    'Reference T_2 (ms)', 'SR-CPMG T_2 (ms)', '(b) T_2 agreement');

% ---------- (c) Combined relative error ----------
ax3 = subplot(1,3,3);
hold(ax3,'on'); box(ax3,'off');

plot([0.5 numPeaks+0.5],[0 0],'--','Color',cRef,'LineWidth',1.2);

rng(10);
offset = 0.16;

for k = 1:numPeaks
    jitter1 = 0.08*(rand(nRep,1)-0.5);
    jitter2 = 0.08*(rand(nRep,1)-0.5);

    % T1
    scatter(k-offset+jitter1, E1(:,k), 24, c1, ...
        'filled', 'MarkerFaceAlpha', 0.30, 'MarkerEdgeAlpha', 0.30);
    errorbar(k-offset, bias1(k), sd1(k), ...
        's', 'Color', c1, 'MarkerFaceColor', c1, ...
        'MarkerEdgeColor','w', 'MarkerSize', 6, ...
        'LineWidth', 1.6, 'CapSize', 10);

    % T2
    scatter(k+offset+jitter2, E2(:,k), 24, c2, ...
        'filled', 'MarkerFaceAlpha', 0.30, 'MarkerEdgeAlpha', 0.30);
    errorbar(k+offset, bias2(k), sd2(k), ...
        'o', 'Color', c2, 'MarkerFaceColor', c2, ...
        'MarkerEdgeColor','w', 'MarkerSize', 6, ...
        'LineWidth', 1.6, 'CapSize', 10);
end

allErrors = [E1(:); E2(:)];
errMax = ceil(max(abs(allErrors))/5)*5 + 5;

xlim([0.5 numPeaks+0.5]);
ylim([-errMax errMax]);
set(gca,'XTick',1:numPeaks,'XTickLabel',peakLabels);
xlabel('Peak');
ylabel('Relative error (%)');
title('(c) T_1 and T_2 relative errors','FontWeight','bold');

% ---- 与图 (d) 统一的坐标轴/网格样式 ----
% set(gca,'FontName','Arial','FontSize',11,'LineWidth',1, ...
%     'TickDir','in', ...
%     'XColor',[0.15 0.15 0.15],'YColor',[0.15 0.15 0.15], ...
%     'GridColor',[0.15 0.15 0.15],'GridAlpha',0.12);
grid on;   % 原生网格，替代原来手画虚线的 for 循环

legend({'Zero error','T_1 repeats','T_1 mean \pm SD','T_2 repeats','T_2 mean \pm SD'}, ...
    'Location','northoutside','Orientation','horizontal','Box','off');
%% ===================== 5. Export =====================
set(fig,'PaperPositionMode','auto');
figureBase = fullfile(outputDir,'SR_CPMG_validation_3panels_brokenAxis');
print(fig,figureBase,'-dpng','-r600');
print(fig,figureBase,'-dpdf','-painters');
savefig(fig,[figureBase '.fig']);
% Export panel (f) separately for assembly into Figures 3/4/S1.
exportgraphics(ax3,fullfile(outputDir,'Fig_f_relative_deviation.png'), ...
    'Resolution',600,'BackgroundColor','white');
exportgraphics(ax3,fullfile(outputDir,'Fig_f_relative_deviation.pdf'), ...
    'ContentType','vector','BackgroundColor','white');

% Export table
Peak = peakLabels(:);
T1_mean_col = T1_mean(:);
T1_sd_col   = T1_sd(:);
T1_bias_col = bias1(:);
T1_sdrel_col = sd1(:);
T1_rmse_col = rmse1(:);

T2_mean_col = T2_mean(:);
T2_sd_col   = T2_sd(:);
T2_bias_col = bias2(:);
T2_sdrel_col = sd2(:);
T2_rmse_col = rmse2(:);

T = table(Peak, T1_mean_col, T1_sd_col, T1_bias_col, T1_sdrel_col, T1_rmse_col, ...
               T2_mean_col, T2_sd_col, T2_bias_col, T2_sdrel_col, T2_rmse_col, ...
    'VariableNames', {'Peak','T1_mean_ms','T1_sd_ms','T1_bias_pct','T1_sd_pct','T1_rmse_pct', ...
                             'T2_mean_ms','T2_sd_ms','T2_bias_pct','T2_sd_pct','T2_rmse_pct'});
% Include independent references and CVs for direct manuscript-table updates.
T.T1_reference_ms = T1_true(:);
T.T2_reference_ms = T2_true(:);
T.T1_CV_pct = cv1(:);
T.T2_CV_pct = cv2(:);
T.A_mean = mean(reshape(fitTable.A,numPeaks,nRep)',1)';
T.A_sd = std(reshape(fitTable.A,numPeaks,nRep)',0,1)';
writetable(T,fullfile(outputDir,'SR_CPMG_validation_3panels_brokenAxis_stats.csv'));
save(fullfile(outputDir,'Validation_source_data.mat'), ...
    'fit_csv','sample_name','fitTable','data','trueVals','peakLabels', ...
    'T1_windows','T2_windows','T');
fprintf('Validation figures and summary saved to: %s\n',outputDir);

fprintf('\n========== Overall results ==========\n');
fprintf('T1: RMSE = %.2f%%, mean bias = %.2f%%\n', sqrt(mean(E1(:).^2)), mean(E1(:)));
fprintf('T2: RMSE = %.2f%%, mean bias = %.2f%%\n', sqrt(mean(E2(:).^2)), mean(E2(:)));
fprintf('=====================================\n');

summaryTable = T;
end

function plot_broken_agreement(ax, xtrue, ymean, ysd, peakLabels, ...
    windows, gapFrac, pointColor, refColor, xlabStr, ylabStr, titleStr)

    nWin = size(windows,1);

    % transformed coordinates
    tx = transform_broken_axis(xtrue, windows, gapFrac);
    ty = transform_broken_axis(ymean, windows, gapFrac);

    % draw diagonal in each window separately
    hold(ax,'on');
    for i = 1:nWin
        x1 = windows(i,1);
        x2 = windows(i,2);
        xx = linspace(x1,x2,100);
        txx = transform_broken_axis(xx, windows, gapFrac);
        tyy = txx; % same transform because x/y use same windows
        plot(ax, txx, tyy, '--', 'Color', refColor, 'LineWidth', 1.2);
    end

    % plot points + vertical errorbars
    for k = 1:numel(xtrue)
        ylow = ymean(k) - ysd(k);
        yhigh = ymean(k) + ysd(k);

        ty_low  = transform_broken_axis(ylow,  windows, gapFrac);
        ty_high = transform_broken_axis(yhigh, windows, gapFrac);

        plot(ax, [tx(k) tx(k)], [ty_low ty_high], '-', ...
            'Color', pointColor, 'LineWidth', 1.4);

        plot(ax, tx(k), ty(k), 'o', ...
            'Color', pointColor, 'MarkerFaceColor', pointColor, ...
            'MarkerSize', 6, 'LineWidth', 1.2);

        text(ax, tx(k), ty(k), ['  ' peakLabels{k}], 'FontSize', 9);
    end

    % axis limits
    fullLen = total_transformed_length(windows, gapFrac);
    xlim(ax,[0 fullLen]);
    ylim(ax,[0 fullLen]);

    % ticks at real-value positions
    tickVals = [];
    for i = 1:nWin
        a = windows(i,1);
        b = windows(i,2);
        cand = nice_ticks_in_range(a,b);
        tickVals = [tickVals cand]; %#ok<AGROW>
    end
    tickVals = unique(tickVals);

    tTick = transform_broken_axis(tickVals, windows, gapFrac);
    valid = ~isnan(tTick);

    set(ax,'XTick',tTick(valid),'XTickLabel',arrayfun(@num2str,tickVals(valid),'UniformOutput',false));
    set(ax,'YTick',tTick(valid),'YTickLabel',arrayfun(@num2str,tickVals(valid),'UniformOutput',false));

    xlabel(ax,xlabStr);
    ylabel(ax,ylabStr);
    title(ax,titleStr,'FontWeight','bold');
    set(ax,'FontSize',10,'LineWidth',1);
    axis(ax,'square');
    grid(ax,'off');

    % draw break marks
    for i = 1:(nWin-1)
        lenCum = sum(windows(1:i,2)-windows(1:i,1)) + (i-1)*gapFrac*(sum(windows(:,2)-windows(:,1)));
        gapSize = gapFrac * sum(windows(:,2)-windows(:,1));

        xBreak = lenCum + gapSize/2;

        yl = ylim(ax);
        xl = xlim(ax);

        % x-axis break mark
        dx = 0.015*range(xl);
        dy = 0.02*range(yl);
        plot(ax,[xBreak-dx xBreak-dx/3],[yl(1)-dy yl(1)+dy],'k','Clipping','off','LineWidth',1);
        plot(ax,[xBreak+dx/3 xBreak+dx],[yl(1)-dy yl(1)+dy],'k','Clipping','off','LineWidth',1);

        % y-axis break mark
        plot(ax,[xl(1)-dy xl(1)+dy],[xBreak-dx xBreak-dx/3],'k','Clipping','off','LineWidth',1);
        plot(ax,[xl(1)-dy xl(1)+dy],[xBreak+dx/3 xBreak+dx],'k','Clipping','off','LineWidth',1);
    end
end

function t = transform_broken_axis(x, windows, gapFrac)
    totalDataLen = sum(windows(:,2)-windows(:,1));
    gapSize = gapFrac * totalDataLen;

    t = nan(size(x));
    cumLen = 0;
    for i = 1:size(windows,1)
        a = windows(i,1);
        b = windows(i,2);
        idx = (x>=a) & (x<=b);
        t(idx) = cumLen + (x(idx)-a);
        cumLen = cumLen + (b-a);
        if i < size(windows,1)
            cumLen = cumLen + gapSize;
        end
    end
end

function L = total_transformed_length(windows, gapFrac)
    totalDataLen = sum(windows(:,2)-windows(:,1));
    gapSize = gapFrac * totalDataLen;
    L = totalDataLen + (size(windows,1)-1)*gapSize;
end

function ticks = nice_ticks_in_range(a,b)
    span = b-a;
    if span <= 2000
        step = 500;
    elseif span <= 5000
        step = 1000;
    else
        step = 2000;
    end
    ticks = ceil(a/step)*step : step : floor(b/step)*step;
    if isempty(ticks)
        ticks = [a b];
    end
end

function [data,referenceValues,peakLabels,sampleName,T] = prepareValidationFitsBCD(T)
    assert(istable(T),'Expected the current experiment fit table.');
    required={'Sample','Repeat','PeakID','PeakName','T1_ms','T2_ms','A','Fit_exitflag'};
    assert(all(ismember(required,T.Properties.VariableNames)), ...
        'The current fit table must include Sample and A.');
    names=unique(lower(strtrim(string(T.Sample))));
    assert(numel(names)==1 && ~ismissing(names(1)), ...
        'The current fit table must contain exactly one identified sample.');
    sampleName=char(names(1));
    % Independent reference measurements are retained; SR fit values come only from the current fit table.
    switch sampleName
        case 'mixture'
            referenceValues=[8441.48 4263.44 14571.07 7112.12 1298.24 1086.11 ...
                1375.30 1171.07 1723.55 1365.82 2778.85 2124.13];
        case 'lactate'
            referenceValues=[12876.3 5480.97 2398.6 1089.01 1271.4 976.39];
        case 'malate'
            referenceValues=[4091.34 3452.87 4145.66 3584.86 890.77 784.51 479.55 433.57];
        otherwise
            error('Unknown sample identity: %s',sampleName);
    end
    K=numel(referenceValues)/2;
    nRep=9;
    assert(height(T)==nRep*K, ...
        'Expected exactly nine repeats for each of the %d sites.',K);
    values=[T.Repeat,T.PeakID,T.T1_ms,T.T2_ms,T.A,T.Fit_exitflag];
    assert(all(isfinite(values(:))),'Fit results contain missing or nonfinite numeric values.');
    assert(all(T.Repeat==fix(T.Repeat) & T.Repeat>=1 & T.Repeat<=nRep) && ...
        all(T.PeakID==fix(T.PeakID) & T.PeakID>=1 & T.PeakID<=K), ...
        'Repeat and PeakID must use the expected integer IDs.');
    assert(all(T.Fit_exitflag>0), ...
        'One or more fits did not converge. Resolve failed fits before plotting.');
    assert(all(T.T2_ms>=10-1e-8 & T.T1_ms>=T.T2_ms-1e-8) && ...
        all(T.T2_ms<=20000+1e-8 & T.T1_ms-T.T2_ms<=20000+1e-8), ...
        'Relaxation estimates do not satisfy the experiment.m fitting bounds.');
    assert(all(T.A>=0.95-1e-8 & T.A<=1.05+1e-8), ...
        'A values must satisfy the fitted SR bounds [0.95,1.05].');
    T=sortrows(T,{'Repeat','PeakID'});
    data=nan(nRep,2*K);
    peakLabels=cell(1,K);
    for k=1:K
        siteNames=unique(strtrim(string(T.PeakName(T.PeakID==k))));
        assert(numel(siteNames)==1 && ~ismissing(siteNames(1)) && strlength(siteNames(1))>0, ...
            'Peak names must be present and consistent across repeats.');
        peakLabels{k}=char(siteNames(1));
        for r=1:nRep
            row=T(T.Repeat==r & T.PeakID==k,:);
            assert(height(row)==1,'Missing or duplicate record: repeat %d, peak %d.',r,k);
            data(r,2*k-1:2*k)=[row.T1_ms,row.T2_ms];
        end
    end
end

function windows = agreement_windows(reference,mu,sd)
    lower=min(reference(:),mu(:)-sd(:));
    upper=max(reference(:),mu(:)+sd(:));
    pad=max(1,max(0.12*(upper-lower),0.02*max(abs([lower upper]),[],2)));
    intervals=sortrows([max(0,lower-pad),upper+pad],1);
    windows=intervals(1,:);
    for k=2:size(intervals,1)
        if intervals(k,1)<=windows(end,2)
            windows(end,2)=max(windows(end,2),intervals(k,2));
        else
            windows(end+1,:)=intervals(k,:); %#ok<AGROW>
        end
    end
end
