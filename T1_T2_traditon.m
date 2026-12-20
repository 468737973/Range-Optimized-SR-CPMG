clc; clear; close all;
% Replay the reported IR/CPMG reference fits from raw data and fixed phases.
% The phase table records candidates from scan 20261220_123350 for the final datasets.
% SavedFit_ms and the manuscript values are used only to compare after refitting.
% Scan and manual modes remain available for independent phase assessment.

%% 1. 用户设置
scriptDir = fileparts(mfilename('fullpath'));
addpath(fullfile(scriptDir, 'help'));
cfg.mode = 'replay';             % 'replay' 读取固定相位；'scan' 扫描；'manual' 手动调相
cfg.phaseFile = fullfile(scriptDir, 'Traditional_reference_phases.csv');
cfg.samples = {'lactate','malate','mixture'};
cfg.manualSample = 'lactate'; cfg.manualPeak = 3; cfg.manualType = 'T1';
cfg.ph0Grid = (-180:0.5:179.5)'; % 一个完整周期；原滑块 ±360° 可换算至此区间
cfg.fineStep = 0.01;             % 对所有粗网格过零区间及最接近目标的4处局部极小值细扫
cfg.ph1 = 0;                    % 度/频谱点；旧程序若也调过 ph1，需在这里另行设置
cfg.LB = 0.5;
cfg.applyBaseline = false;      % 传统 IR / CPMG 直接对相位校正后的实部积分
cfg.baselineWidth = 30;
cfg.t0First = 67; cfg.t0Step = 48; % 保持原来的逐行对齐方式
cfg.irCoefficientBounds = [0, 2]; % 保持旧代码 C 的范围；并非论文拟合约束的自动更改
cfg.TBounds_ms = [1e-3, 1e7];    % 正弛豫时间；不允许非物理负值
cfg.minSignalFraction = 0.02;   % 仅作低强度警示，不用此阈值筛掉匹配候选
cfg.makeFigures = true;
cfg.outputDir = fullfile(scriptDir, 'Traditional_PhaseScan', datestr(now,'yyyymmdd_HHMMSS'));
% 每个样品目录下 1 为 IR，2 为 CPMG。
cfg.relativeDataRoot = fullfile(scriptDir, 'rawdata_topspin');

%% 2. 三个样品；范围保留原脚本中的数值及多重峰分段
samples(1).name = 'lactate';
samples(1).manualChecks = [3, 1, 18.192960]; % 位点、测量列（1=IR）、手动验证的 ph0（度）
samples(1).left = {12530, [29683 29829], [36838 36963 37092 37222]};
samples(1).right = {12556, [29716 29865], [36850 36978 37107 37233]};
samples(1).reference = [12876.3 5480.97; 2398.6 1089.01; 1271.4 976.39];
samples(1).paperDisplay = [12876.3 5481; 2398.6 1089; 1271.4 976.4];
samples(1).paperDigits = [1 0; 1 0; 1 1];
samples(2).name = 'malate';
samples(2).manualChecks = zeros(0,3);
samples(2).left = {13578, 13864, [30039 30186], [34274 34406 34536]+5};
samples(2).right = {13599, 13894, [30067 30214], [34289 34422 34553]+15};
samples(2).reference = [4091.34 3452.87; 4145.66 3584.86; 890.77 784.51; 479.55 433.57];
samples(2).paperDisplay = [4091.3 3452.9; 4145.7 3584.9; 890.8 784.5; 479.6 433.6];
samples(2).paperDigits = ones(4,2);
samples(3).name = 'mixture';
samples(3).manualChecks = zeros(0,3);
samples(3).left = {12388,29626,[33959 34085 34211], ...
    [35355 35481 35607 35729],[37037 37157 37292],[37849 37974 38095 38228]};
samples(3).right = {12413,29663,[33991 34115 34240], ...
    [35381 35511 35645 35756],[37061 37183 37311],[37868 37999 38120 38247]};
samples(3).reference = [8441.48 4263.44;14571.07 7112.12;1298.24 1086.11; ...
    1375.30 1171.07;1723.55 1365.82;2778.85 2124.13];
samples(3).paperDisplay = [8441.5 4263.4;14571.1 7112.1;1298.2 1086.1; ...
    1375.3 1171.1;1723.6 1365.8;2778.9 2124.1];
samples(3).paperDigits = ones(6,2);
% reference：现有 experiment.m 中较高精度的参考值；paperDisplay/paperDigits：
% 当前 MRL_HongShi.pdf 表1的显示值/小数位数。两种比较都保存，不混淆其精度。

%% 3. 运行；每个样品/实验只读取并变换一次原始数据
if ~exist('lsqcurvefit','file')
    error('本程序与旧版一样需要 Optimization Toolbox 的 lsqcurvefit。');
end
if strcmpi(cfg.mode, 'replay')
    cfg.outputDir = fullfile(scriptDir,'Traditional_Replay',datestr(now,'yyyymmdd_HHMMSS_FFF'));
    replayTraditionalPhases(cfg,samples);
elseif strcmpi(cfg.mode, 'manual')
    s = samples(strcmp({samples.name},cfg.manualSample));
    typeIdx = find(strcmp({'T1','T2'},cfg.manualType),1);
    assert(isscalar(s) && ~isempty(typeIdx), '检查 manualSample / manualType。');
    dataPath = resolveTraditionalPath(cfg,s,typeIdx);
    k = cfg.manualPeak;
    [res,t,curve] = LoadBrukerFit_Precision(dataPath,s.left{k},s.right{k},cfg.manualType,cfg);
    fprintf('%s site %d %s = %.6f ms\n',s.name,k,cfg.manualType,res(2));
elseif strcmpi(cfg.mode, 'scan')
    mkdir(cfg.outputDir);
    save(fullfile(cfg.outputDir,'scan_settings.mat'),'cfg','samples');
    writeScanNotes(cfg);
    summaryRows = {}; skippedRows = {};
    for si = 1:numel(samples)
        s = samples(si);
        if ~any(strcmp(s.name,cfg.samples)), continue; end
        for typeIdx = 1:2
            fitTypes = {'T1','T2'}; fitType = fitTypes{typeIdx};
            dataPath = resolveTraditionalPath(cfg,s,typeIdx);
            listNames = {'vdlist','vclist'};
            required = {'ser','acqus',listNames{typeIdx}};
            missing = required(~cellfun(@(f) exist(fullfile(dataPath,f),'file')==2,required));
            if ~isempty(missing)
                msg = sprintf('缺少 %s',strjoin(missing,', '));
                warning('%s %s 跳过：%s\n路径：%s',s.name,fitType,msg,dataPath);
                skippedRows(end+1,:) = {s.name,fitType,dataPath,msg}; %#ok<SAGROW>
                continue;
            end
            [spectra,t] = readTraditionalSpectra(dataPath,fitType,cfg);
            for k = 1:numel(s.left)
                fprintf('\n%s %s site %d：扫描 ph0 ...\n',s.name,fitType,k);
                z = integrateComplexPeak(spectra,s.left{k},s.right{k},cfg);
                target = s.reference(k,typeIdx);
                paperValue = s.paperDisplay(k,typeIdx);
                digits = s.paperDigits(k,typeIdx);
                coarse = scanPhases(z,t,cfg.ph0Grid,fitType,cfg);
                % 细扫范围由粗扫结果选择；拟合本身不使用任何目标值。
                finePhases = refinementPhases(coarse,target,cfg);
                checks = s.manualChecks(:,1)==k & s.manualChecks(:,2)==typeIdx;
                manualPhases = s.manualChecks(checks,3);
                finePhases = setdiff(union(finePhases,manualPhases),coarse.Ph0_deg);
                scan = sortrows([coarse;scanPhases(z,t,finePhases,fitType,cfg)],'Ph0_deg');
                scan.Reference_ms = repmat(target,height(scan),1);
                scan.PaperDisplay_ms = repmat(paperValue,height(scan),1);
                scan.Delta_ms = scan.T_ms-target;
                scan.RelativeError_pct = 100*scan.Delta_ms/target;
                scan.MatchesPaper = scan.ValidFit & ...
                    round(scan.T_ms*10^digits)/10^digits == paperValue;
                scan.LowSignal = scan.SignalFraction < cfg.minSignalFraction;
                stem = sprintf('%s_%s_site%02d',s.name,fitType,k);
                writetable(scan,fullfile(cfg.outputDir,[stem '_all_phases.csv']));
                writetable(scan(scan.MatchesPaper,:),fullfile(cfg.outputDir,[stem '_paper_matches.csv']));
                manualCheck = scan(ismember(scan.Ph0_deg,manualPhases),:);
                if ~isempty(manualCheck)
                    writetable(manualCheck,fullfile(cfg.outputDir,[stem '_manual_check.csv']));
                    fprintf('手动复核 ph0=%+.6f°，%s=%.6f ms，差值=%+.6f ms，R2=%.6f\n', ...
                        manualCheck.Ph0_deg,fitType,manualCheck.T_ms,manualCheck.Delta_ms,manualCheck.R2);
                    if cfg.makeFigures && manualCheck.ValidFit
                        yCheck = real(z*exp(1i*pi*manualCheck.Ph0_deg/180));
                        [~,~,checkParams] = fitPhaseCurve(t,yCheck,fitType,cfg);
                        plotPhaseScan(scan,z,t,manualCheck,checkParams,fitType,target,paperValue, ...
                            [stem '_manual_check'],cfg,spectra,s.left{k},s.right{k},'Manual phase check');
                    end
                end
                good = find(scan.ValidFit);
                if isempty(good)
                    best = scan([],:);
                    summaryRows(end+1,:) = {s.name,fitType,k,target,paperValue,NaN,NaN,NaN, ...
                        NaN,NaN,NaN,NaN,false,0,NaN,false,dataPath}; %#ok<SAGROW>
                    warning('%s：没有收敛的有效拟合，查看 all_phases.csv。',stem);
                else
                    [~,j] = min(abs(scan.Delta_ms(good))); best = scan(good(j),:);
                    [~,~,fitParams] = fitPhaseCurve(t,real(z*exp(1i*pi*best.Ph0_deg/180)),fitType,cfg);
                    summaryRows(end+1,:) = {s.name,fitType,k,target,paperValue,best.Ph0_deg, ...
                        best.T_ms,best.Delta_ms,best.RelativeError_pct,best.R2,best.IR_C, ...
                        best.SignalFraction,best.MatchesPaper,nnz(scan.MatchesPaper), ...
                        max(scan.T_ms(good))-min(scan.T_ms(good)),best.LowSignal,dataPath}; %#ok<SAGROW>
                    fprintf('最接近参考值的候选 ph0=%+.2f°, %s=%.6f ms, 差值=%+.6f ms, R2=%.6f\n', ...
                        best.Ph0_deg,fitType,best.T_ms,best.Delta_ms,best.R2);
                    fprintf('按论文显示精度匹配的网格点：%d（非独立解的数量）。\n',nnz(scan.MatchesPaper));
                    if best.LowSignal, warning('最接近候选的实部信号很弱，请检查色散谱形/噪声影响。'); end
                    if cfg.makeFigures
                        plotPhaseScan(scan,z,t,best,fitParams,fitType,target,paperValue,stem,cfg, ...
                            spectra,s.left{k},s.right{k},'Closest candidate');
                    end
                end
                left = s.left{k}; right = s.right{k}; %#ok<NASGU>
                save(fullfile(cfg.outputDir,[stem '.mat']), ...
                    'scan','best','manualCheck','z','t','cfg','s','k','fitType','dataPath','left','right');
                summary = cell2table(summaryRows,'VariableNames',summaryNames());
                writetable(summary,fullfile(cfg.outputDir,'phase_scan_summary.csv'));
            end
        end
    end
    if ~isempty(skippedRows)
        writetable(cell2table(skippedRows,'VariableNames', ...
            {'Sample','FitType','DataPath','Reason'}),fullfile(cfg.outputDir,'skipped_datasets.csv'));
    end
    if isempty(summaryRows)
        warning('没有可处理的数据。请设置数据路径，见输出目录的 README.txt。');
    else
        disp(summary);
    end
    fprintf('\n输出目录：%s\n最接近候选不代表原始相位，尤其要检查匹配列表和谱图。\n',cfg.outputDir);
else
    error('cfg.mode 必须是 replay、scan 或 manual。');
end

%% 固定相位复算
function replayTraditionalPhases(cfg,samples)
    assert(isfile(cfg.phaseFile),'找不到固定相位表：%s',cfg.phaseFile);
    phases = readtable(cfg.phaseFile,'TextType','string');
    required = {'Sample','FitType','Site','Ph0_deg','Ph1_deg_per_point','Pivot','SavedFit_ms','PhaseSource'};
    assert(all(ismember(required,phases.Properties.VariableNames)), ...
        '固定相位表缺少所需列：%s',cfg.phaseFile);
    assert(all(ismember(cfg.samples,{samples.name})), 'cfg.samples 含有未知样品。');
    mkdir(cfg.outputDir);
    copyfile(cfg.phaseFile,fullfile(cfg.outputDir,'phases_used.csv'));
    save(fullfile(cfg.outputDir,'replay_settings.mat'),'cfg','samples');
    summary = table();
    fitTypes = {'T1','T2'};
    listNames = {'vdlist','vclist'};
    for si = 1:numel(samples)
        s = samples(si);
        if ~any(strcmp(s.name,cfg.samples)), continue; end
        for typeIdx = 1:numel(fitTypes)
            fitType = fitTypes{typeIdx};
            dataPath = resolveTraditionalPath(cfg,s,typeIdx);
            files = {'ser','acqus',listNames{typeIdx}};
            for j = 1:numel(files)
                assert(isfile(fullfile(dataPath,files{j})), '缺少数据文件：%s',fullfile(dataPath,files{j}));
            end
            [spectra,t] = readTraditionalSpectra(dataPath,fitType,cfg);
            for k = 1:numel(s.left)
                idx = strcmp(phases.Sample,s.name) & strcmp(phases.FitType,fitType) & phases.Site==k;
                assert(nnz(idx)==1,'固定相位表应恰好包含一条记录：%s %s site %d',s.name,fitType,k);
                phase = phases(idx,:);
                assert(all(isfinite([phase.Ph0_deg,phase.Ph1_deg_per_point,phase.Pivot])) && ...
                    phase.Pivot==round(phase.Pivot) && phase.Pivot>=1 && phase.Pivot<=size(spectra,2), ...
                    '固定相位或 pivot 无效：%s %s site %d',s.name,fitType,k);
                phaseCfg = cfg;
                phaseCfg.ph1 = phase.Ph1_deg_per_point;
                phaseCfg.pivot = phase.Pivot;
                left = s.left{k};
                right = s.right{k};
                z = integrateComplexPeak(spectra,left,right,phaseCfg);
                y = real(z*exp(1i*pi*phase.Ph0_deg/180));
                [T,stats,p] = fitPhaseCurve(t,y,fitType,phaseCfg);
                reference = s.reference(k,typeIdx);
                paperValue = s.paperDisplay(k,typeIdx);
                digits = s.paperDigits(k,typeIdx);
                matchesPaper = stats.valid && round(T*10^digits)/10^digits==paperValue;
                savedDelta = T-phase.SavedFit_ms;
                result = table(string(s.name),string(fitType),k,phase.Ph0_deg, ...
                    phase.Ph1_deg_per_point,phase.Pivot,T,phase.SavedFit_ms,savedDelta, ...
                    reference,T-reference,paperValue,matchesPaper,stats.R2,p(3), ...
                    stats.exitflag,stats.valid,phase.PhaseSource, ...
                    'VariableNames',{'Sample','FitType','Site','Ph0_deg','Ph1_deg_per_point', ...
                    'Pivot','T_ms','SavedFit_ms','DeltaFromSaved_ms','Reference_ms', ...
                    'DeltaFromReference_ms','PaperDisplay_ms','MatchesPaper','R2','IR_C', ...
                    'ExitFlag','ValidFit','PhaseSource'});
                if isempty(summary)
                    summary = result;
                else
                    summary = [summary;result]; %#ok<AGROW>
                end
                stem = sprintf('%s_%s_site%02d',s.name,fitType,k);
                save(fullfile(cfg.outputDir,[stem '.mat']),'result','phase','phaseCfg', ...
                    't','y','p','z','left','right','dataPath');
                fprintf('%s: %.6f ms, delta from saved fit = %+.6g ms\n',stem,T,savedDelta);
                if ~matchesPaper || abs(savedDelta)>0.05
                    warning('%s: fixed-phase re-fit differs from the recorded reference. See traditional_replay_summary.csv.',stem);
                end
                if cfg.makeFigures && stats.valid
                    plotPhaseScan([],z,t,result,p,fitType,reference,paperValue,stem, ...
                        phaseCfg,spectra,left,right,'Saved phase');
                end
            end
            writetable(summary,fullfile(cfg.outputDir,'traditional_replay_summary.csv'));
        end
    end
    fprintf('Traditional replay outputs: %s\n',cfg.outputDir);
end

%% 批量扫描函数
function names = summaryNames()
    names = {'Sample','FitType','Site','Reference_ms','PaperDisplay_ms', ...
        'ClosestPh0_deg','FittedT_ms','Delta_ms','RelativeError_pct','R2','IR_C', ...
        'SignalFraction','MatchesPaper','MatchingGridPoints','TSpanOverScan_ms','LowSignal','DataPath'};
end

function path = resolveTraditionalPath(cfg,s,typeIdx)
    path = fullfile(cfg.relativeDataRoot,s.name,num2str(typeIdx));
end

function [spectra,t] = readTraditionalSpectra(dataPath,fitType,cfg)
    fidPath = fullfile(dataPath,'ser');
    swHz = ReadTopspinParam(fidPath,'SW_h');
    td = ReadTopspinParam(fidPath,'TD');
    assert(isscalar(swHz) && swHz>0 && isscalar(td) && td>0,'无效 SW_h / TD。');
    if strcmpi(fitType,'T1')
        f = fopen(fullfile(dataPath,'vdlist'),'r');
        assert(f>=0,'无法打开 vdlist。');
        raw = textscan(f,'%s'); fclose(f); raw=raw{1}; t=zeros(numel(raw),1);
        for j=1:numel(raw)
            token=regexp(raw{j},'^([+-]?[\d.]+(?:[eE][+-]?\d+)?)([munsp]?)$','tokens','once');
            assert(~isempty(token),'无法解析 vdlist 时间：%s',raw{j});
            if numel(token)<2 || isempty(token{2}), unit='s'; else, unit=token{2}; end
            units={'s','m','u','n','p'}; factors=[1000,1,1e-3,1e-6,1e-9];
            t(j)=str2double(token{1})*factors(strcmp(units,unit));
        end
    else
        vc=load(fullfile(dataPath,'vclist'),'-ascii');
        % 与旧代码一致：P1=10us, P2=20us, D20=1000us。没有替换真实采样表。
        t=(10/2+(2*1000+20)*vc(:))*1e-3;
    end
    assert(all(isfinite(t) & t>=0) && numel(t)>=3,'无效时间表。');
    % 保留原读取和动态对齐策略；不在本次调相诊断中另行更换处理流程。
    [fid,~,~]=GetFIdFromBidary(fidPath,td,numel(t),2);
    spectra=zeros(size(fid));
    window=exp(-pi*cfg.LB*(0:size(fid,2)-1)/swHz);
    for j=1:size(fid,1)
        shifted=circshift(fid(j,:),[0,-(cfg.t0First+(j-1)*cfg.t0Step-1)]);
        spectra(j,:)=ifftshift(ifft(shifted.*window));
    end
end

function z = integrateComplexPeak(spectra,left,right,cfg)
    n=size(spectra,2); z=zeros(size(spectra,1),1);
    assert(numel(left)==numel(right) && all(left>=1 & right<=n & left<right), ...
        '积分范围无效或超出频谱长度。');
    pivot = phasePivot(cfg,n); % ph1=0 时 pivot 对结果无影响
    for k=1:numel(left)
        idx=left(k):right(k);
        local=spectra(:,idx).*exp(1i*pi/180*cfg.ph1*(idx-pivot));
        if cfg.applyBaseline
            base=[max(1,left(k)-cfg.baselineWidth):left(k)-1, ...
                right(k)+1:min(n,right(k)+cfg.baselineWidth)];
            assert(numel(base)>=2,'基线拟合点不足。');
            X=[ones(numel(base),1),base(:)-mean(base)];
            Xpeak=[ones(numel(idx),1),idx(:)-mean(base)];
            baseSpec=spectra(:,base).*exp(1i*pi/180*cfg.ph1*(base-pivot));
            local=local-(Xpeak*(X\baseSpec.')).';
        end
        z=z+trapz(idx,local,2);
    end
    % 线性基线拟合、积分与统一 ph0 旋转可交换：
    % y(ph0)=real(z*exp(1i*ph0*pi/180))。只计算一次复数积分，加速扫描。
end

function pivot = phasePivot(cfg,n)
    if isfield(cfg,'pivot')
        pivot = cfg.pivot;
    else
        pivot = round((n+1)/2);
    end
end

function scan = scanPhases(z,t,phases,fitType,cfg)
    values=nan(numel(phases),9);
    for j=1:numel(phases)
        y=real(z*exp(1i*pi*phases(j)/180));
        [T,stats,p]=fitPhaseCurve(t,y,fitType,cfg);
        C=NaN; if strcmpi(fitType,'T1'), C=p(3); end
        values(j,:)=[phases(j),T,stats.R2,stats.NRMSE,p(1),C, ...
            norm(y)/max(norm(z),realmin),stats.exitflag,stats.valid];
        if mod(j,200)==0
            fprintf('  已扫描 %d / %d 个相位\n',j,numel(phases));
            drawnow limitrate;
        end
    end
    scan=array2table(values,'VariableNames',{'Ph0_deg','T_ms','R2','NRMSE','S0', ...
        'IR_C','SignalFraction','ExitFlag','ValidFit'});
    scan.ValidFit=logical(scan.ValidFit);
end

function [T,stats,p] = fitPhaseCurve(t,y,fitType,cfg)
    T=NaN; p=[NaN NaN NaN];
    stats=struct('R2',NaN,'NRMSE',NaN,'exitflag',0,'valid',false);
    scale=max(abs(y));
    if ~isfinite(scale) || scale<=realmin, return; end
    yn=y(:)/scale; x=t(:);
    if strcmpi(fitType,'T1')
        model=@(a,x) a(1)*(1-a(3)*exp(-x/a(2)));
        lb=[-inf,cfg.TBounds_ms(1),cfg.irCoefficientBounds(1)];
        ub=[inf,cfg.TBounds_ms(2),cfg.irCoefficientBounds(2)];
    else
        model=@(a,x) a(1)*exp(-x/a(2));
        lb=[-inf,cfg.TBounds_ms(1)]; ub=[inf,cfg.TBounds_ms(2)];
    end
    % 归一化只改善优化器尺度；不取绝对值，不改变积分轨迹/拟合模型。
    % 三组固定初值与目标值无关，减少旧版单初值/幅度尺度造成的数值假匹配。
    starts=[100,1000,10000]; bestSSE=inf; bestFlag=0; bestP=[];
    options=optimset('Display','off','MaxIter',500,'MaxFunEvals',3000, ...
        'TolFun',1e-12,'TolX',1e-10);
    for initialT=starts
        if strcmpi(fitType,'T1')
            shape=1-min(max(2,lb(3)),ub(3))*exp(-x/initialT);
            a0=[dot(shape,yn)/max(dot(shape,shape),realmin),initialT,min(max(2,lb(3)),ub(3))];
        else
            shape=exp(-x/initialT);
            a0=[dot(shape,yn)/max(dot(shape,shape),realmin),initialT];
        end
        [a,sse,~,flag]=lsqcurvefit(model,a0,x,yn,lb,ub,options);
        if flag>0 && isfinite(sse) && sse<bestSSE
            bestSSE=sse; bestP=a; bestFlag=flag;
        end
    end
    if isempty(bestP), return; end
    p(1:numel(bestP))=bestP; p(1)=p(1)*scale; T=p(2);
    stats.R2=1-bestSSE/max(sum((yn-mean(yn)).^2),realmin);
    stats.NRMSE=sqrt(bestSSE/numel(yn)); stats.exitflag=bestFlag;
    stats.valid=isfinite(T) && T>lb(2)*(1+1e-5) && T<ub(2)*(1-1e-5);
end

function phases = refinementPhases(scan,target,cfg)
    e=scan.T_ms-target; e(~scan.ValidFit)=NaN;
    d=abs(e); centers=[];
    for j=2:numel(e)-1
        if isfinite(d(j)) && d(j)<=d(j-1) && d(j)<=d(j+1)
            centers(end+1)=j; %#ok<AGROW>
        end
    end
    good=find(isfinite(d));
    if isempty(good), phases=zeros(0,1); return; end
    [~,j]=min(d(good)); centers=unique([centers,good(j)]);
    [~,order]=sort(d(centers)); centers=centers(order(1:min(4,numel(order))));
    cross=find(isfinite(e(1:end-1)) & isfinite(e(2:end)) & e(1:end-1).*e(2:end)<=0);
    centers=unique([centers(:);cross(:);cross(:)+1]);
    step=max(diff(scan.Ph0_deg)); phases=[];
    for j=centers(:)'
        phases=[phases;(scan.Ph0_deg(j)-step:cfg.fineStep:scan.Ph0_deg(j)+step)']; %#ok<AGROW>
    end
    phases=unique(round((mod(phases+180,360)-180)*1e8)/1e8);
end

function plotPhaseScan(scan,z,t,best,p,fitType,target,paperValue,stem,cfg,spectra,left,right,phaseLabel)
    fig=figure('Color','w','Name',stem,'Visible','off','Position',[100 100 1000 1000]);
    if isempty(scan)
        nRows = 2;
    else
        nRows = 3;
        subplot(3,1,1); good=scan.ValidFit;
        plot(scan.Ph0_deg(good),scan.T_ms(good),'.','MarkerSize',4); hold on;
        yline(target,'k--','Reference'); yline(paperValue,'g:','Paper display');
        plot(scan.Ph0_deg(scan.MatchesPaper),scan.T_ms(scan.MatchesPaper),'ro','MarkerSize',3);
        xlabel('ph0 (deg)'); ylabel([fitType ' (ms)']); grid on;
        title([stem ' : target-matching diagnostic (not recovered historical phase)'],'Interpreter','none');
    end
    subplot(nRows,1,nRows-1);
    y=real(z*exp(1i*pi*best.Ph0_deg/180));
    x=linspace(min(t),max(t),400)';
    if strcmpi(fitType,'T1'), yp=p(1)*(1-p(3)*exp(-x/p(2)));
    else, yp=p(1)*exp(-x/p(2)); end
    plot(t,y,'ko',x,yp,'r-'); grid on; xlabel('Time (ms)'); ylabel('Signed integral');
    title(sprintf('%s: ph0=%+.6f deg, T=%.6f ms, R2=%.6f', ...
        phaseLabel,best.Ph0_deg,best.T_ms,best.R2));
    subplot(nRows,1,nRows); hold on;
    [~,frame]=max(abs(z)); offset=0; ticks=[]; labels={};
    n=size(spectra,2); pivot=phasePivot(cfg,n);
    for k=1:numel(left)
        idx=max(1,left(k)-cfg.baselineWidth):min(n,right(k)+cfg.baselineWidth);
        sp=real(spectra(frame,idx).*exp(1i*pi/180*(best.Ph0_deg+cfg.ph1*(idx-pivot))));
        xx=offset+(1:numel(idx)); plot(xx,sp,'Color',[.5 .5 .5]);
        if cfg.applyBaseline
            baseMask=idx<left(k) | idx>right(k);
            coeff=polyfit(idx(baseMask),sp(baseMask),1);
            sp=sp-polyval(coeff,idx);
            plot(xx,sp,'b-');
        end
        peakMask=idx>=left(k) & idx<=right(k);
        plot(xx(peakMask),sp(peakMask),'r-','LineWidth',1.2);
        ticks(end+1)=mean(xx(peakMask)); %#ok<AGROW>
        labels{end+1}=sprintf('%d:%d',left(k),right(k)); %#ok<AGROW>
        offset=xx(end)+10;
    end
    set(gca,'XTick',ticks,'XTickLabel',labels); grid on;
    xlabel('Juxtaposed windows (labels: original spectrum indices)'); ylabel('Real spectrum');
    title(sprintf('Spectrum row %d: candidate phase; red = integrated regions',frame));
    saveas(fig,fullfile(cfg.outputDir,[stem '.png']));
    savefig(fig,fullfile(cfg.outputDir,[stem '.fig'])); close(fig);
end

function writeScanNotes(cfg)
    f=fopen(fullfile(cfg.outputDir,'README.txt'),'w','n','UTF-8');
    assert(f>=0,'无法创建输出说明。'); cleaner=onCleanup(@() fclose(f)); %#ok<NASGU>
    fprintf(f,['ph0 扫描用于历史处理参数诊断。目标值不参与拟合，只参与扫描后的比较。\n' ...
        'phase_scan_summary.csv：每峰最接近现有高精度参考值的候选。\n' ...
        '*_all_phases.csv：全部粗扫与局部细扫记录，包括失败/低信号候选。\n' ...
        '*_manual_check.csv 及同名图：指定的手动相位复核。\n' ...
        '*_paper_matches.csv：四舍五入后与论文表1显示值一致的全部已扫描相位。\n' ...
        '*.mat：复数积分 z、真实时间表、扫描结果、范围、参数、路径等。\n' ...
        '*.png / *.fig：相位扫描、候选拟合、最强积分帧的局部实部谱形（红色为积分区）。\n' ...
        'skipped_datasets.csv：缺失数据路径；不要用 SR-CPMG 原始数据替代传统测量数据。\n\n' ...
        '一个完整周期粗扫，随后在过零区间和4处最接近目标的局部极小值附近细扫；\n' ...
        '细扫不是整个周期的穷举，不保证覆盖极窄匹配区；可减小 ph0Grid 步长。\n' ...
        'MatchingGridPoints 是网格点数，不是独立相位解数；没有匹配时不会强行更改目标/数据。\n' ...
        'S0 可正可负，因此相差180度通常得到相同 T，无法据此区分吸收峰正负。\n' ...
        'LowSignal 仅标记实部信号范数小于复数积分范数 %.3f 的候选；\n' ...
        '信号接近零时可能靠噪声得到偶然匹配；高 R2 也不能代替吸收谱形的检查。\n' ...
        '基线校正 (0=关闭，1=开启)：%d。\n' ...
        'ph1 固定为 %.8g 度/点，pivot 为频谱中心；若历史 ph1 非零，请另行核对。\n' ...
        '旧脚本 IR 系数 C 范围0–2原样保留；若论文用其他约束，需要独立确认。\n' ...
        '扫描使用归一化积分、三个固定初值与正 T 约束，以减小数值优化假象。\n' ...
        '因此不会刻意复现原单初值拟合可能存在的未收敛/负 T 结果。\n' ...
        '全局 ph0 对理想等相位曲线只改变幅度，弛豫时间可能几乎不变。\n' ...
        '最接近候选不能证明原来使用的相位；应检查原谱形、拟合质量、预处理及历史日志。\n'], ...
        cfg.minSignalFraction,cfg.applyBaseline,cfg.ph1);
end

%% 原手动模式（保留，CPMG删除未使用的第三个拟合参数，T限定为正）
% --- 主处理函数 (LoadBrukerFit_Precision) ---
function [res, t, TdecayCurve] = LoadBrukerFit_Precision(dataPath, left, right, fitType, cfg)
    %% 1. 读取参数与原始数据
    fidPath = [dataPath '/ser'];
    swHz = ReadTopspinParam(fidPath, 'SW_h');
    fidpoints = ReadTopspinParam(fidPath, 'TD');
    ByteOrder = 2;

    % 解析时间轴与拟合公式
    if strcmpi(fitType, 'T1')
        file = [dataPath '/vdlist'];
        fid_list = fopen(file, 'r'); raw_vd = textscan(fid_list, '%s'); fclose(fid_list);
        raw_vd = raw_vd{1}; t = zeros(length(raw_vd), 1);
        for i = 1:length(raw_vd)
            str = raw_vd{i};
            if contains(str, 'm'), t(i) = str2double(erase(str, 'm'));
            elseif contains(str, 'u'), t(i) = str2double(erase(str, 'u'))/1000;
            else, t(i) = str2double(erase(str, 's'))*1000; end
        end
        % T1 三参数反转恢复拟合公式: S = A * (1 - C * exp(-t/T1))
        fitFormula = @(a, x) a(1) * (1 - a(3) * exp(-x / a(2))); 
        a0 = [2000, 1000, 2];
    elseif strcmpi(fitType, 'T2')
        P1 = 10; D20 = 1000; P2 = P1 * 2; 
        file = [dataPath '/vclist'];
        vcList = load(file, '-ascii');
        t = (P1/2 + (2*D20 + P2) * vcList) * 1e-3; 
        % T2 单指数衰减拟合公式: S = A * exp(-t/T2)
        fitFormula = @(a, x) a(1) * exp(-x / a(2)); 
        a0 = [1, 100]; 
    elseif strcmpi(fitType, 'T2(project)')
        P1 = 10; D20 = 1000; P2 = P1 * 2; 
        file = [dataPath '/vclist'];
        vcList = load(file, '-ascii');
        t = (P1/2 + (4*D20 + 5*P1) * vcList) * 1e-3; 
        % T2 单指数衰减拟合公式: S = A * exp(-t/T2)
        fitFormula = @(a, x) a(1) * exp(-x / a(2)); 
        a0 = [1, 100]; 
    else
        error('未知的 fitType');
    end

    SizeTD1 = numel(t);
    [fid, ~, ~] = GetFIdFromBidary(fidPath, fidpoints, SizeTD1, ByteOrder);

    fid_all = reshape(fid.', 1, []);
    figure('Name', '原始 FID');
    plot(abs(fid_all)); title('Raw FID All');
   
    %% 2. 动态逐行对齐与切趾处理
    fprintf('正在执行动态回波对齐与FFT...\n');
    spec_all = zeros(size(fid));
    dt = 1/swHz;
    t0_idx_init = cfg.t0First;

    for i = 1:size(fid,1)
        % 计算偏移 (可根据实际情况调整公式)
        t0_idx = t0_idx_init + (i-1)*cfg.t0Step; %13C
        % % t0_idx = t0_idx_init + (i-1)*112; %1H 乳酸
        % 循环移位对齐
        fid_shifted = circshift(fid(i, :), [0, -(t0_idx-1)]);

        % 切趾 (Apodization)
        time_vector = (0:length(fid_shifted)-1) * dt;
        window = exp(-pi * cfg.LB * time_vector);

        % FFT 得到频谱
        spec_all(i, :) = ifftshift(ifft(fid_shifted .* window));
    end
    
    %% 3. 交互式相位校正 (仅需校正信号最强的一帧)
    % calIdx = 1; % 默认取第一帧进行校正
    fprintf('请在弹出的窗口中进行相位校正，完成后点击“确认”。\n');
    % [ph0, ph1, pivot] = ManualPhaseToolWithPivot(spec_all(calIdx, :));
    [ph0, ph1, pivot] = ManualPhaseToolWithPivot(spec_all(1, :));
    %% 4. 统一应用相位参数、基线矫正与多区间积分
    % =================== 新增选项 ===================
    apply_baseline_correction = cfg.applyBaseline;
    % ==============================================
    
    TdecayCurve = zeros(1, SizeTD1);
    n = size(spec_all, 2);
    freq_axis = (1:n) - pivot; 
    baseline_width = cfg.baselineWidth; % 设置用于基线拟合的左右端点宽度
    
    % 动态设置窗口名称
    if apply_baseline_correction
        fig_name = '实部预览及积分区域高亮 (已开启基线矫正)';
    else
        fig_name = '实部预览及积分区域高亮 (已关闭基线矫正)';
    end
    figure('Name', fig_name, 'Position', [100, 100, 1300, 800]);
    
    for i = 1:SizeTD1
        % 施加相位校正并取实部
        corrected = spec_all(i, :) .* exp(1i * (ph0 * pi/180 + ph1 * pi/180 * freq_axis));
        real_spec = real(corrected);
        
        % 初始化校正后数据变量
        corrected_base_spec = real_spec; 
        
        % 初始化当前谱图积分总和
        temp_integral = 0;
        
        % 设置子图
        subplot(ceil(sqrt(SizeTD1)), ceil(sqrt(SizeTD1)), i);
        hold on;
        
        % 初始化用于记录高亮区域 Y 轴最值的变量
        y_min = inf;
        y_max = -inf;
        
        for k = 1:length(left)
            % 1. 定义积分区间和局部可视化区间
            idx_peak = left(k):right(k);
            idx_local = max(1, left(k)-baseline_width) : min(n, right(k)+baseline_width);
            
            if apply_baseline_correction
                % -------- 开启基线矫正 --------
                % 定义基线评估区间并防止越界
                idx_base = [left(k)-baseline_width : left(k)-1, right(k)+1 : right(k)+baseline_width];
                idx_base = idx_base(idx_base > 0 & idx_base <= n);
                
                % 拟合局部基线（一次多项式）
                p = polyfit(idx_base, real_spec(idx_base), 1);
                
                % 生成拟合基线并校正局部数据
                local_baseline = polyval(p, idx_local);
                corrected_base_spec(idx_local) = real_spec(idx_local) - local_baseline;
                
                % 可视化绘图
                h1 = plot(idx_local, real_spec(idx_local), 'Color', [0.7 0.7 0.7], 'LineStyle', '--'); % 原谱图 (灰虚线)
                h2 = plot(idx_local, local_baseline, 'g--', 'LineWidth', 1.2);                         % 拟合基线 (绿虚线)
                h3 = plot(idx_local, corrected_base_spec(idx_local), 'b', 'LineWidth', 1);             % 矫正后谱图 (蓝实线)
                h4 = plot(idx_peak, corrected_base_spec(idx_peak), 'r', 'LineWidth', 1.5);             % 积分区域 (红实线)
                
                % 更新局部区域的最值
                y_min = min([y_min, min(corrected_base_spec(idx_local)), min(real_spec(idx_local))]);
                y_max = max([y_max, max(corrected_base_spec(idx_local)), max(real_spec(idx_local))]);
            else
                % -------- 不进行基线矫正 --------
                corrected_base_spec(idx_local) = real_spec(idx_local);
                
                % 可视化绘图 (只画相位后数据和积分区域)
                h3 = plot(idx_local, corrected_base_spec(idx_local), 'b', 'LineWidth', 1);             % 当前谱图 (蓝实线)
                h4 = plot(idx_peak, corrected_base_spec(idx_peak), 'r', 'LineWidth', 1.5);             % 积分区域 (红实线)
                
                % 更新局部区域的最值
                y_min = min([y_min, min(corrected_base_spec(idx_local))]);
                y_max = max([y_max, max(corrected_base_spec(idx_local))]);
            end
            
            % 2. 对数据进行积分并累加
            temp_integral = temp_integral + trapz(idx_peak, corrected_base_spec(idx_peak));
        end
        
        TdecayCurve(i) = temp_integral;
        
        % 自动缩放X轴，使画面聚焦在积分区域附近
        xlim([min(left)-baseline_width-50, max(right)+baseline_width+50]);
        
        % 自动缩放Y轴
        y_margin = (y_max - y_min) * 0.15; 
        if y_margin == 0
            y_margin = 1; 
        end
        ylim([y_min - y_margin, y_max + y_margin]);
        title(sprintf('Echo/IR %d', i));
        
        % 在第一个子图上添加图例 (根据模式动态生成)
        if i == 1
            if apply_baseline_correction
                legend([h1, h2, h3, h4], {'原始相位后数据', '局部拟合基线', '基线矫正后数据', '实际积分区域'}, 'Location', 'best', 'FontSize', 8);
            else
                legend([h3, h4], {'相位校正后数据', '实际积分区域'}, 'Location', 'best', 'FontSize', 8);
            end
        end
        hold off;
    end

    %% 5. 曲线拟合
    fprintf('正在进行非线性拟合...\n');
    x = t(:); 
    % 将信号进行处理
    y = TdecayCurve(:);
    options = optimset('Display','off');
    if strcmpi(fitType, 'T1')
        lb = [-inf, eps, 0]; ub = [inf, inf, 2];
    else
        lb = [-inf, eps]; ub = [inf, inf];
    end
    % lb = double([-inf, 5000,0]); ub = double([inf, 5000,2]);
    [res, ~] = lsqcurvefit(fitFormula, a0, x, y, lb, ub, options);

    % 绘制最终拟合曲线
    figure('Color', 'w', 'Name', '最终弛豫拟合曲线', 'Position', [300, 300, 700, 500]);
    plot(x, y, 'ko', 'MarkerFaceColor', 'y', 'MarkerSize', 8, 'DisplayName', 'Integral'); hold on;

    x_fit = linspace(min(x), max(x), 200);
    plot(x_fit, fitFormula(res, x_fit), 'r-', 'LineWidth', 2, 'DisplayName', 'Fitted Curve');

    grid on; 
    xlabel('Time (ms)', 'FontSize', 12); 
    ylabel('Intensity', 'FontSize', 12);
    title(sprintf('Fitting Result: S0 = %.1f, %s = %.2f ms', res(1), fitType, res(2)), 'FontSize', 14);
    legend('Location', 'best');
end

% --- 辅助函数：手动相位工具 ---
function [final_ph0, final_ph1, pivot] = ManualPhaseToolWithPivot(spec)
    n = length(spec);
    h_pick = figure('Name', '选择 Pivot', 'Color', 'w');
    plot(abs(spec)); grid on; 
    title('请点击谱峰最高处中心（Pivot），然后按 Enter 键');
    [pivot, ~] = ginput(1); 
    pivot = round(pivot); 
    close(h_pick);

    freq_axis = (1:n) - pivot; 
    fig = figure('Name', '调整相位', 'Position', [200, 200, 800, 500]);
    ax = axes('Position', [0.1, 0.3, 0.8, 0.6]);
    hPlot = plot(ax, real(spec), 'b'); grid on;

    setappdata(fig, 'raw_spec', spec);
    setappdata(fig, 'freq_axis', freq_axis);
    setappdata(fig, 'hPlot', hPlot);

    % 零阶相位滑块 (Ph0)
    sld0 = uicontrol('Style', 'slider', 'Min', -360, 'Max', 360, 'Value', 0, ...
        'Position', [150, 100, 500, 20], 'Tag', 'sld0');
    uicontrol('Style', 'text', 'Position', [100, 100, 40, 20], 'String', 'Ph0:');

    % 一阶相位滑块 (Ph1)
    sld1 = uicontrol('Style', 'slider', 'Min', -1e-2, 'Max', 1e-2, 'Value', 0, ...
        'Position', [150, 60, 500, 20], 'Tag', 'sld1');
    uicontrol('Style', 'text', 'Position', [100, 60, 40, 20], 'String', 'Ph1:');

    addlistener(sld0, 'Value', 'PostSet', @(s, e) refreshPlot(fig));
    addlistener(sld1, 'Value', 'PostSet', @(s, e) refreshPlot(fig));
    uicontrol('Style', 'pushbutton', 'String', '确认校正', 'Position', [350, 15, 100, 30], 'Callback', 'uiresume(gcbf)');

    uiwait(fig);
    final_ph0 = sld0.Value; 
    final_ph1 = sld1.Value; 
    close(fig);
end

function refreshPlot(fig)
    spec = getappdata(fig, 'raw_spec'); 
    freq_axis = getappdata(fig, 'freq_axis'); 
    hPlot = getappdata(fig, 'hPlot');

    ph0 = findobj(fig, 'Tag', 'sld0').Value; 
    ph1 = findobj(fig, 'Tag', 'sld1').Value;

    corrected = spec .* exp(1i * (ph0 * pi/180 + ph1 * pi/180 * freq_axis));
    set(hPlot, 'YData', real(corrected));
end
