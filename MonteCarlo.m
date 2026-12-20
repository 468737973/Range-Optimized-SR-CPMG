%% =============================================================
% Three-method comparison with narrowly bounded sequence efficiency A
%   (1) Optimized SR-CPMG: 10 paired points
%   (2) Log-spaced SR-CPMG: 20 paired points (two-arm design)
%   (3) Log-spaced IR + CPMG: 10 TI + 10 TE points, SEPARATE fits
% A is the recovery-efficiency coefficient in S = S0*(1-A*exp(-TR/T1))*exp(-TE/T2)
%   SR:   A in [0.95, 1.05]   (nominal 1)
%   IR:   A in [1.95, 2.05]   (nominal 2)
%   CPMG: fit [B,T2] only, S = B*exp(-TE/T2); no fitted recovery A
% Monte Carlo: relative RMSE / Bias / SD; duration; equal time
%% =============================================================
clear; close all; clc;
rng_seed = 2026;
rng(rng_seed,'twister');

%% 1. User settings
scriptDir = fileparts(mfilename('fullpath'));
% Empty: automatically look for matching saved results near this script/pwd.
% To reuse an older result elsewhere, enter its full MAT-file path here.
existing_results_file = '';
force_recompute = false; % true explicitly bypasses saved results
make_diagnostic_plots = true; % false skips the original large diagnostic/scatter figures
showNumbers = true; % numbers in supplementary heatmaps only
manualLimits = struct('S2',[],'S3',[],'S4',[]);
cache_root = fullfile(scriptDir,'MC_Results');
max_T1 = 20000; % ms
max_T2 = 10000; % ms
N_MC = 2000;
use_parallel = true;
do_equal_time_MC = true;
S0_true = 1000;
SNR = 10;

% --- A nominal values and allowed half-width ---
A_nom_SR   = 1;
A_nom_IR   = 2;
A_nom_CPMG = 0;      % data generator only: fully recovered CPMG
A_half     = 0.05;   % SR and IR coefficient windows are +/- 0.05
A_min_SR   = A_nom_SR   - A_half;   % 0.95
A_max_SR   = A_nom_SR   + A_half;   % 1.05
A_min_IR   = A_nom_IR   - A_half;   % 1.95
A_max_IR   = A_nom_IR   + A_half;   % 2.05

Tacq_ms = 1000;
IR_prep_ms = 5*max_T1;
CPMG_prep_ms = 5*max_T1;
SR_overhead_ms = 0;
IR_overhead_ms = 0;
CPMG_overhead_ms = 0;

% 输出目录：与第一个脚本相同的命名风格，图片统一放这里
% The figure directory is selected AFTER finding or saving the matching run.
% 正文图2固定色标；超界数值保留原值并标*，不改动MC结果。
fig2_rmse_limits = [0 15];
fig2_gain_limits = [-80 80];

% Ground-truth T1/T2 space, retaining only T2<=T1
N_T1 = 15; N_T2 = 15;
T1_values = linspace(500,max_T1,N_T1);
T2_values = linspace(500,max_T2,N_T2);
[T1_grid,T2_grid] = ndgrid(T1_values,T2_values);
T1_list = T1_grid(:); T2_list = T2_grid(:);
valid = T2_list <= T1_list;
T1_list = T1_list(valid); T2_list = T2_list(valid);
num_peaks = numel(T1_list);

%% 2. Method 1: optimized SR-CPMG (10 points)
SR_opt_Tsr_ms = [100 912 2574 6248 8998 16187 16235 20932 38045 70937];
SR_opt_TE_ms  = [100 100 154 685 100 977 100 1093 5233 100];
X_opt = [SR_opt_Tsr_ms(:)/1000, SR_opt_TE_ms(:)/1000, ...
         A_nom_SR*ones(numel(SR_opt_Tsr_ms),1)];

%% 3. Method 2: log SR-CPMG (20 paired points)
N_arm = 10;
Tsr_min = 100; Tsr_max = 5*max_T1;
TE_min  = 100; TE_max  = 5*max_T2;
log_Tsr_arm = round(logspace(log10(Tsr_min),log10(Tsr_max),N_arm));
log_TE_arm  = round(logspace(log10(TE_min), log10(TE_max),N_arm));
SR_log_Tsr_ms = [log_Tsr_arm, repmat(Tsr_max,1,N_arm)];
SR_log_TE_ms  = [repmat(TE_min,1,N_arm), log_TE_arm];
X_logSR = [SR_log_Tsr_ms(:)/1000, SR_log_TE_ms(:)/1000, ...
           A_nom_SR*ones(20,1)];

%% 4. Method 3: log IR+CPMG (10+10 points)
N_IR = 10; N_CPMG = 10;
IR_TI_ms   = round(logspace(log10(100),log10(5*max_T1),N_IR));
CPMG_TE_ms = round(logspace(log10(100),log10(5*max_T2),N_CPMG));
IR_TE_ms   = ones(size(IR_TI_ms));
X_IR   = [IR_TI_ms(:)/1000,   IR_TE_ms(:)/1000,   A_nom_IR  *ones(N_IR,1)];
X_CPMG = [zeros(N_CPMG,1),    CPMG_TE_ms(:)/1000, A_nom_CPMG*ones(N_CPMG,1)];
X_IRCPMG = [X_IR; X_CPMG];

%% 5. Acquisition times
method_names = {'Log IR+CPMG','Log SR-CPMG','Optimized SR-CPMG'};
short_names  = {'Log IR+CPMG','Log SR','Opt SR'};
X_methods = {X_IRCPMG,X_logSR,X_opt};
time_opt_ms   = sum(SR_opt_Tsr_ms(:)+SR_opt_TE_ms(:)+Tacq_ms+SR_overhead_ms);
time_logSR_ms = sum(SR_log_Tsr_ms(:)+SR_log_TE_ms(:)+Tacq_ms+SR_overhead_ms);
time_IR_ms    = sum(IR_prep_ms  +IR_TI_ms(:)  +IR_TE_ms(:)  +Tacq_ms+IR_overhead_ms);
time_CPMG_ms  = sum(CPMG_prep_ms+CPMG_TE_ms(:)+Tacq_ms+CPMG_overhead_ms);
time_IRCPMG_ms = time_IR_ms + time_CPMG_ms;
time_ms = [time_IRCPMG_ms,time_logSR_ms,time_opt_ms];
common_budget_ms = max(time_ms);
NA_equal = common_budget_ms./time_ms;

fprintf('\n========== Sequence acquisition time ==========\n');
for m=1:3
    fprintf('%-20s: %8.3f min (%2d points); normalized NA=%5.2f\n', ...
        method_names{m},time_ms(m)/60000,size(X_methods{m},1),NA_equal(m));
end
fprintf('IR subset = %.2f min, CPMG subset = %.2f min\n', ...
    time_IR_ms/60000,time_CPMG_ms/60000);

disp('Log SR-CPMG sampling (ms):');
disp(table((1:20)',SR_log_Tsr_ms(:),SR_log_TE_ms(:), ...
    'VariableNames',{'Step','Tsr_ms','TE_ms'}));

%% 6. Fitting configuration
% SR-CPMG (methods 2,3): [S0,T1,T2,A_SR] with A_SR in [0.95,1.05]
% IR+CPMG  (method 1): IR   [S0,T1,A_IR]   with A_IR   in [1.95,2.05]
%                      CPMG [B,T2], with free amplitude B and no recovery A
%                      independent 3-parameter IR and 2-parameter CPMG fits
initial_SR   = [S0_true, 5, 2.5, A_nom_SR];
lb_SR        = [0, 0.001, 0.001, A_min_SR];
ub_SR        = [Inf, 200, 200,   A_max_SR];

initial_IR   = [S0_true, 5,   A_nom_IR];
lb_IR        = [0, 0.001, A_min_IR];
ub_IR        = [Inf, 200, A_max_IR];

initial_CPMG = [S0_true, 2.5];
lb_CPMG      = [0, 0.001];
ub_CPMG      = [Inf, 200];

%% 6b. Match saved results before creating solvers or starting a parallel pool
% Plot settings and file paths are excluded: editing a figure must not rerun MC.
legacy_expected = struct();
legacy_expected.T1_values = T1_values;
legacy_expected.T2_values = T2_values;
legacy_expected.T1_list = T1_list;
legacy_expected.T2_list = T2_list;
legacy_expected.S0_true = S0_true;
legacy_expected.SNR = SNR;
legacy_expected.N_MC = N_MC;
legacy_expected.A_nom_SR = A_nom_SR;
legacy_expected.A_nom_IR = A_nom_IR;
legacy_expected.A_nom_CPMG = A_nom_CPMG;
legacy_expected.A_half = A_half;
legacy_expected.A_min_SR = A_min_SR;
legacy_expected.A_max_SR = A_max_SR;
legacy_expected.A_min_IR = A_min_IR;
legacy_expected.A_max_IR = A_max_IR;
legacy_expected.initial_SR = initial_SR;
legacy_expected.lb_SR = lb_SR;
legacy_expected.ub_SR = ub_SR;
legacy_expected.initial_IR = initial_IR;
legacy_expected.lb_IR = lb_IR;
legacy_expected.ub_IR = ub_IR;
legacy_expected.initial_CPMG = initial_CPMG;
legacy_expected.lb_CPMG = lb_CPMG;
legacy_expected.ub_CPMG = ub_CPMG;
legacy_expected.do_equal_time_MC = do_equal_time_MC;
legacy_expected.time_ms = time_ms;
legacy_expected.common_budget_ms = common_budget_ms;
legacy_expected.NA_equal = NA_equal;
legacy_expected.X_methods = X_methods;
legacy_expected.SR_opt_Tsr_ms = SR_opt_Tsr_ms;
legacy_expected.SR_opt_TE_ms = SR_opt_TE_ms;
legacy_expected.SR_log_Tsr_ms = SR_log_Tsr_ms;
legacy_expected.SR_log_TE_ms = SR_log_TE_ms;
legacy_expected.IR_TI_ms = IR_TI_ms;
legacy_expected.CPMG_TE_ms = CPMG_TE_ms;
cache_config = legacy_expected;
cache_config.schema_version = 1;
cache_config.rng_seed = rng_seed;
cache_config.solver_settings = struct('SpecifyObjectiveGradient',true, ...
    'MaxIterations',200,'MaxFunctionEvaluations',1000, ...
    'FunctionTolerance',1e-8,'StepTolerance',1e-8);
% Capture numerical engine source, excluding every plotting function.
sourceText = fileread([mfilename('fullpath') '.m']);
sourceText = strrep(sourceText,char(13),'');
engineStart = regexp(sourceText,'^function r = calc_metrics','start','lineanchors');
engineEnd = regexp(sourceText,'^function fig = plot_metrics3','start','lineanchors');
assert(numel(engineStart)==1 && numel(engineEnd)==1 && engineEnd>engineStart, ...
    'Cannot identify the MC numerical engine for cache validation.');
driverStart = regexp(sourceText,'^opts = optimoptions','start','lineanchors');
driverEnd = regexp(sourceText,'^%% 7b\. Save completed results','start','lineanchors');
assert(numel(driverStart)==1 && numel(driverEnd)==1 && driverEnd>driverStart, ...
    'Cannot identify the simulation driver for cache validation.');
cache_config.engine_source = [sourceText(driverStart:driverEnd-1), ...
    sourceText(engineStart:engineEnd-1)];
[result_file,cache_kind] = findMatchingMCCache( ...
    existing_results_file,force_recompute,cache_root,scriptDir, ...
    cache_config,legacy_expected);
if ~isempty(result_file)
    D = load(result_file,'results_base','results_equal');
    results_base = D.results_base;
    if isfield(D,'results_equal'), results_equal = D.results_equal;
    else, results_equal = []; end
    validateMCResults(results_base,num_peaks,N_MC,'base');
    if do_equal_time_MC
        validateMCResults(results_equal,num_peaks,N_MC,'equal-time');
    end
    run_outdir = fileparts(result_file);
    fprintf('Reusing saved %s results; ALL MC fits skipped:\n%s\n',cache_kind,result_file);
else
    fprintf('No matching saved results (or force_recompute=true). Running MC.\n');
opts = optimoptions('lsqcurvefit','Display','off', ...
    'SpecifyObjectiveGradient',true, ...
    'MaxIterations',200,'MaxFunctionEvaluations',1000, ...
    'FunctionTolerance',1e-8,'StepTolerance',1e-8);

if use_parallel
    if ~(license('test','Distrib_Computing_Toolbox') && exist('parpool','file')==2)
        warning('Parallel Computing Toolbox unavailable: serial fitting.');
        use_parallel = false;
    else
        try
            if isempty(gcp('nocreate')); parpool('local'); end
        catch ME
            warning('Failed to launch parallel pool: %s',ME.message);
            use_parallel = false;
        end
    end
end

%% 7. Monte Carlo
empty_result = struct('Bias',[],'SD',[],'RMSE',[],'Estimates',[]);
results_base  = repmat(empty_result,num_peaks,3);
results_equal = repmat(empty_result,num_peaks,3);

for p=1:num_peaks
    theta_true = [S0_true,T1_list(p)/1000,T2_list(p)/1000];  % [S0,T1,T2]
    sigma_original = S0_true/SNR;
    fprintf('Peak %2d/%2d: T1=%7.1f ms, T2=%7.1f ms\n', ...
        p,num_peaks,T1_list(p),T2_list(p));
    for m=1:3
        X = X_methods{m};
        pure_signal = fixed_sequence_signal(theta_true,X);  % uses X(:,3) nominal
        if m==1
            estimates = monte_carlo_fit_ir_cpmg_separate( ...
                X,pure_signal,sigma_original,N_MC,N_IR, ...
                initial_IR,initial_CPMG,lb_IR,ub_IR,lb_CPMG,ub_CPMG, ...
                opts,use_parallel);
        else
            estimates = monte_carlo_fit(X,pure_signal,sigma_original, ...
                N_MC,initial_SR,lb_SR,ub_SR,opts,use_parallel);
        end
        results_base(p,m) = calc_metrics(estimates,[theta_true,NaN]);

        if do_equal_time_MC
            sigma_equal = sigma_original/sqrt(NA_equal(m));
            if m==1
                estimates = monte_carlo_fit_ir_cpmg_separate( ...
                    X,pure_signal,sigma_equal,N_MC,N_IR, ...
                    initial_IR,initial_CPMG,lb_IR,ub_IR,lb_CPMG,ub_CPMG, ...
                    opts,use_parallel);
            else
                estimates = monte_carlo_fit(X,pure_signal,sigma_equal, ...
                    N_MC,initial_SR,lb_SR,ub_SR,opts,use_parallel);
            end
            results_equal(p,m) = calc_metrics(estimates,[theta_true,NaN]);
        end
    end
end

%% 7b. Save completed results BEFORE plotting
validateMCResults(results_base,num_peaks,N_MC,'base');
if do_equal_time_MC, validateMCResults(results_equal,num_peaks,N_MC,'equal-time'); end
if ~isfolder(cache_root), mkdir(cache_root); end
run_outdir = fullfile(cache_root,['run_' datestr(now,'yyyymmdd_HHMMSS_FFF')]);
if isfolder(run_outdir), run_outdir = tempname(cache_root); end
mkdir(run_outdir);
is_complete = true;
rng_after_mc = rng;
matlab_version = version;
pending_file = fullfile(run_outdir,'Monte_Carlo_results_pending.mat');
save(pending_file, ...
    'results_base','results_equal', ...
    'T1_values','T2_values','T1_list','T2_list','S0_true','SNR', ...
    'A_nom_SR','A_nom_IR','A_nom_CPMG','A_half', ...
    'A_min_SR','A_max_SR','A_min_IR','A_max_IR', ...
    'initial_SR','lb_SR','ub_SR','initial_IR','lb_IR','ub_IR', ...
    'initial_CPMG','lb_CPMG','ub_CPMG', ...
    'N_MC','do_equal_time_MC','time_ms','common_budget_ms','NA_equal', ...
    'method_names','X_methods','SR_opt_Tsr_ms','SR_opt_TE_ms', ...
    'SR_log_Tsr_ms','SR_log_TE_ms','IR_TI_ms','CPMG_TE_ms', ...
    'cache_config','is_complete','rng_seed','rng_after_mc','matlab_version','-v7.3');
result_file = fullfile(run_outdir,'Monte_Carlo_results.mat');
[save_ok,save_message] = movefile(pending_file,result_file);
assert(save_ok,'Could not finalize saved MC results: %s',save_message);
fprintf('Completed MC results saved to: %s\n',result_file);
end
outputDir = fullfile(pwd,'MC_Figures');
if ~isfolder(outputDir), mkdir(outputDir); end

%% 8. Optional diagnostic figures
if make_diagnostic_plots
% 修改：接收各绘图函数返回的 figure 句柄，便于统一保存
figMetricsBase = plot_metrics3(results_base,short_names,'Same per-scan SNR');

figTime = figure('Color','w','Name','Acquisition time comparison','Position',[100 100 900 450]);
b = bar(time_ms/60000,0.55);
b.FaceColor='flat'; b.CData=[0.89 0.47 0.18;0.24 0.66 0.49;0.13 0.44 0.76];
set(gca,'XTick',1:3,'XTickLabel',method_names); xtickangle(15);
ylabel('Total acquisition time (min)'); grid on; box on;
for m=1:3
    text(m,time_ms(m)/60000,sprintf(' %.1f min',time_ms(m)/60000), ...
        'HorizontalAlignment','center','VerticalAlignment','bottom');
end
title('Total acquisition time (includes assumed recovery preparation)');

figMetricsEqual = [];
if do_equal_time_MC
    figMetricsEqual = plot_metrics3(results_equal,short_names, ...
        sprintf('Equal total time (%.1f min)',common_budget_ms/60000));
end

end

%% 9. Main and supplementary figures
if do_equal_time_MC
    results_to_plot = results_equal;
    heatmap_title = sprintf('Equal total time = %.1f min',common_budget_ms/60000);
else
    results_to_plot = results_base;
    heatmap_title = 'Same per-scan SNR';
end
if make_diagnostic_plots
    figHeatmaps = plot_heatmaps3(results_to_plot,T1_values,T2_values,T1_list,T2_list, ...
        short_names,heatmap_title,outputDir,fig2_rmse_limits,fig2_gain_limits);
end
% 直接导出完整2x2正文图2，无需手动拼接四张图片。
figPaper2 = plot_paper_figure2(results_to_plot,T1_values,T2_values, ...
    T1_list,T2_list,heatmap_title,SNR,N_MC, ...
    fig2_rmse_limits,fig2_gain_limits,outputDir);

%% 10. Optional scatter diagnostics
if make_diagnostic_plots
figScatterBase = plot_scatter3(results_base,T1_list,T2_list,short_names, ...
    sprintf('Same per-scan SNR | %d trials',N_MC));
figScatterEqual = [];
if do_equal_time_MC
    figScatterEqual = plot_scatter3(results_equal,T1_list,T2_list,short_names, ...
        sprintf('Equal total time | %d trials',N_MC));
end

end

%% 11. Text table
print_metrics(results_base,T1_list,T2_list,method_names,'Same per-scan SNR');
if do_equal_time_MC
    print_metrics(results_equal,T1_list,T2_list,method_names,'Equal total time');
end

%% 12. Supplementary figures (merged from MonteCarlo_draw.m)
supplementDir = fullfile(pwd,'MC_Supplement_Figures_Replot');
if ~isfolder(supplementDir), mkdir(supplementDir); end
suppMethodNames = {'Log IR+CPMG','Log SR-CPMG','Optimized SR-CPMG'};
plot_one_supp_figure(results_to_plot,T1_values,T2_values,T1_list,T2_list, ...
    'RMSE','S2','Supplementary Figure S2. Absolute nRMSE (%)', ...
    suppMethodNames,heatmap_title,SNR,N_MC,manualLimits.S2,showNumbers,supplementDir);
plot_one_supp_figure(results_to_plot,T1_values,T2_values,T1_list,T2_list, ...
    'Bias','S3','Supplementary Figure S3. Bias (%)', ...
    suppMethodNames,heatmap_title,SNR,N_MC,manualLimits.S3,showNumbers,supplementDir);
plot_one_supp_figure(results_to_plot,T1_values,T2_values,T1_list,T2_list, ...
    'SD','S4','Supplementary Figure S4. Standard deviation (%)', ...
    suppMethodNames,heatmap_title,SNR,N_MC,manualLimits.S4,showNumbers,supplementDir);
fprintf('Main figures: %s\nSupplementary figures: %s\n',outputDir,supplementDir);

%% ================= Local functions =================

function r = calc_metrics(est,truth)
    % est columns: [amplitude,T1,T2,A]; Method 1 reports B_CPMG and A=NaN.
    % truth = [S0,T1,T2,NaN]
    error = est - truth;
    r.Bias  = 100*mean(error,1,'omitnan')./truth;
    r.SD    = 100*std(est,0,1,'omitnan')./truth;
    r.RMSE  = 100*sqrt(mean(error.^2,1,'omitnan'))./truth;
    r.Estimates = est;
end

function est = monte_carlo_fit(X,pure,sigma,N_MC,initial_params,lb,ub,opts,use_parallel)
    % SR-CPMG: 4-parameter joint fit [S0,T1,T2,A_SR]
    Yall = pure(:) + sigma*randn(numel(pure),N_MC);
    est = zeros(N_MC,4);
    if use_parallel
        parfor k=1:N_MC
            est(k,:) = lsqcurvefit(@sr_cpmg_signal_jac,initial_params, ...
                X,Yall(:,k),lb,ub,opts);
        end
    else
        for k=1:N_MC
            est(k,:) = lsqcurvefit(@sr_cpmg_signal_jac,initial_params, ...
                X,Yall(:,k),lb,ub,opts);
        end
    end
end

function est = monte_carlo_fit_ir_cpmg_separate(X,pure,sigma,N_MC,N_IR, ...
    initial_IR,initial_CPMG,lb_IR,ub_IR,lb_CPMG,ub_CPMG,opts,use_parallel)
    % IR subset:   3-parameter fit [S0, T1, A_IR]   with A_IR   in [1.95,2.05]
    % CPMG subset: 2-parameter fit [B,T2], S=B*exp(-TE/T2).
    % These two fits are independent; report B_CPMG as the amplitude column.
    % The fixed IR readout TE is absorbed into its own amplitude, so IR and
    % CPMG amplitudes are not averaged. Output: [B_CPMG,T1,T2,NaN].
    Yall = pure(:) + sigma*randn(numel(pure),N_MC);
    TI = X(1:N_IR,1);
    TE = X(N_IR+1:end,2);
    est = nan(N_MC,4);
    if use_parallel
        parfor k=1:N_MC
            fitIR   = lsqcurvefit(@ir_model_jac,   initial_IR, ...
                TI,Yall(1:N_IR,k),       lb_IR,   ub_IR,   opts);
            fitCPMG = lsqcurvefit(@cpmg_model_jac, initial_CPMG, ...
                TE,Yall(N_IR+1:end,k),   lb_CPMG, ub_CPMG, opts);
            est(k,:) = [fitCPMG(1), fitIR(2), fitCPMG(2), NaN];
        end
    else
        for k=1:N_MC
            fitIR   = lsqcurvefit(@ir_model_jac,   initial_IR, ...
                TI,Yall(1:N_IR,k),       lb_IR,   ub_IR,   opts);
            fitCPMG = lsqcurvefit(@cpmg_model_jac, initial_CPMG, ...
                TE,Yall(N_IR+1:end,k),   lb_CPMG, ub_CPMG, opts);
            est(k,:) = [fitCPMG(1), fitIR(2), fitCPMG(2), NaN];
        end
    end
end

function [F,J] = ir_model_jac(theta,TI)
    % theta = [S0, T1, A_IR]
    S0=theta(1); T1=theta(2); A=theta(3);
    E=exp(-TI./T1);
    F=S0.*(1-A.*E);
    if nargout>1
        J=[1-A.*E, -S0.*A.*E.*TI./(T1.^2), -S0.*E];
    end
end

function [F,J] = cpmg_model_jac(theta,TE)
    % theta = [B,T2]. Any constant signal scaling is absorbed into B.
    % Adding a second multiplicative amplitude would be unidentifiable.
    B=theta(1); T2=theta(2);
    E=exp(-TE./T2);
    F=B.*E;
    if nargout>1
        J=[E, B.*E.*TE./(T2.^2)];
    end
end

function [F,J] = sr_cpmg_signal_jac(theta,X)
    % theta = [S0, T1, T2, A_SR]
    S0=theta(1); T1=theta(2); T2=theta(3); A=theta(4);
    TR=X(:,1); TE=X(:,2);
    E1=exp(-TR./T1); E2=exp(-TE./T2);
    B=1-A.*E1;
    F=S0.*B.*E2;
    if nargout>1
        J=[B.*E2, -S0.*A.*E1.*TR./(T1.^2).*E2, ...
           F.*TE./(T2.^2), -S0.*E1.*E2];
    end
end

function F = fixed_sequence_signal(theta,X)
    % Data generator; A comes from X(:,3) nominal value
    S0=theta(1); T1=theta(2); T2=theta(3);
    F=S0.*(1-X(:,3).*exp(-X(:,1)./T1)).*exp(-X(:,2)./T2);
end

% 修改：返回 figure 句柄，供主脚本统一保存
function fig = plot_metrics3(results,method_names,fig_title)
    metrics={'RMSE','Bias','SD'};
    colors=[0.89 0.47 0.18;0.24 0.66 0.49;0.13 0.44 0.76];
    n=size(results,1);
    fig = figure('Color','w','Name',fig_title,'Position',[55 40 1550 950]);
    for k=1:3
        for par=1:2
            subplot(3,2,(k-1)*2+par);
            data=zeros(n,3);
            for p=1:n
                for m=1:3
                    v=results(p,m).(metrics{k});
                    data(p,m)=v(par+1);
                end
            end
            bh=bar(data,'grouped');
            for m=1:3; bh(m).FaceColor=colors(m,:); end
            set(gca,'XTick',1:n,'XTickLabel',compose('P%d',1:n));
            xtickangle(45); ylabel([metrics{k} ' (%)']);
            title(sprintf('T%d %s',par,metrics{k})); grid on; box on;
            if strcmp(metrics{k},'Bias'); yline(0,'k-'); end
            if k==1 && par==1
                legend(method_names,'Location','best');
            end
        end
    end
    sgtitle(fig_title,'FontWeight','bold');
end

% 修改：返回 figure 句柄
function fig = plot_heatmaps3(results,T1_values,T2_values,T1_list,T2_list,names, ...
        fig_title,outputDir,paperRmseLimits,paperGainLimits)
    metrics={'RMSE','Bias','SD'};
    nT1=numel(T1_values); nT2=numel(T2_values);
    comparison_pairs = [1 2; 1 3; 2 3];
    comparison_names = {'Log SR_CPMG vs IR+CPMG', ...
                        'Opt SR_CPMG vs IR+CPMG', ...
                        'Opt SR_CPMG vs Log SR_CPMG'};
    fig = figure('Color','w','Name','Three-method T1-T2 heatmaps', ...
        'Position',[20 30 2100 1200]);
    tiledlayout(6,6,'TileSpacing','compact','Padding','compact');
    for k=1:3
        for par=1:2
            M=nan(nT2,nT1,3);
            for p=1:numel(T1_list)
                [~,ix]=min(abs(T1_values-T1_list(p)));
                [~,iy]=min(abs(T2_values-T2_list(p)));
                for m=1:3
                    v=results(p,m).(metrics{k});
                    M(iy,ix,m)=v(par+1);
                end
            end
            gains=nan(nT2,nT1,3);
            for j=1:3
                ref=M(:,:,comparison_pairs(j,1));
                target=M(:,:,comparison_pairs(j,2));
                if k==2
                    gains(:,:,j)=abs(ref)-abs(target);
                else
                    valid=isfinite(ref) & ref>0 & isfinite(target);
                    tmp=nan(nT2,nT1);
                    tmp(valid)=100*(ref(valid)-target(valid))./ref(valid);
                    gains(:,:,j)=tmp;
                end
            end
            abs_values=M(isfinite(M));
            if isempty(abs_values), scale=1;
            else, scale=max(abs(abs_values)); if scale==0; scale=1; end
            end
            gain_values=gains(isfinite(gains));
            if isempty(gain_values), gscale=1;
            else, gscale=max(abs(gain_values)); if gscale==0; gscale=1; end
            end
            for c=1:6
                ax = nexttile((k-1)*12+(par-1)*6+c);
                if c<=3
                    data=M(:,:,c);
                    if k==2
                        limits=[-scale scale]; cmap=bwr_cmap(256);
                    else
                        limits=[0 scale]; cmap=parula(256);
                    end
                    ttl=sprintf('T%d %s | %s',par,metrics{k},names{c});
                else
                    j=c-3;
                    data=gains(:,:,j);
                    limits=[-gscale gscale];
                    cmap=bwr_cmap(256);
                    ttl=sprintf('T%d %s | %s',par,metrics{k},comparison_names{j});
                end
                draw_heatmap(data,T1_values/1000,T2_values/1000,limits,cmap);
                title(ttl,'FontSize',9);
                cb=colorbar; cb.FontSize=7;
                if c>3 && k==2
                    cb.Label.String='pp';
                else
                    cb.Label.String='%';
                end
                % Export this tile only, including its colorbar.
                % A standalone temporary figure avoids clipping in tiledlayout.
                tempFig = figure('Visible','off','Color','w', ...
                    'Position',[100 100 700 610]);
                tempAx = copyobj(ax,tempFig);
                set(tempAx,'Units','normalized','Position',[0.13 0.14 0.67 0.76]);
                % 原先用于手动拼图的四张独立PNG也采用正文图2的色标。
                if k==1 && (c==3 || c==5)
                    axes(tempAx); %#ok<LAXES>
                    cla(tempAx);
                    if c==3
                        paperLimits=paperRmseLimits; paperMap=parula(256);
                        paperTitle=sprintf('T_%d nRMSE | Optimized SR-CPMG',par);
                    else
                        paperLimits=paperGainLimits; paperMap=bwr_cmap(257);
                        paperTitle=sprintf('T_%d nRMSE reduction vs IR+CPMG',par);
                    end
                    draw_heatmap(data,T1_values/1000,T2_values/1000,paperLimits,paperMap);
                    title(tempAx,paperTitle,'FontSize',12,'FontWeight','normal');
                    if any(isfinite(data(:)) & ...
                            (data(:)<paperLimits(1) | data(:)>paperLimits(2)))
                        annotation(tempFig,'textbox',[.1 .01 .8 .04], ...
                            'String','* Exact value lies outside the displayed color range.', ...
                            'EdgeColor','none','HorizontalAlignment','center','FontSize',9);
                    end
                end
                tempCb = colorbar(tempAx);
                tempCb.FontSize = 9;
                tempCb.Label.String = cb.Label.String;
                if k==1 && c==3
                    tempCb.Label.String='nRMSE (%)';
                    tempCb.Ticks=linspace(paperRmseLimits(1),paperRmseLimits(2),4);
                elseif k==1 && c==5
                    tempCb.Label.String='Reduction (%)';
                    tempCb.Ticks=linspace(paperGainLimits(1),paperGainLimits(2),5);
                end
                tempAx.FontSize = 10;
                if c<=3
                    methodTag = {'IR_CPMG','Log_SR','Opt_SR'};
                    tag = methodTag{c};
                else
                    pairTag = {'LogSR_vs_IRCPMG','OptSR_vs_IRCPMG','OptSR_vs_LogSR'};
                    tag = pairTag{c-3};
                end
                outName = sprintf('T%d_%s_%s.png',par,metrics{k},tag);
                exportgraphics(tempFig,fullfile(outputDir,outName), ...
                    'Resolution',300,'BackgroundColor','white');
                close(tempFig);
            end
        end
    end
    sgtitle(['T1-T2 heatmaps | ' fig_title ' | Positive gain favors the target method'], ...
        'FontSize',14,'FontWeight','bold');
end

function fig=plot_paper_figure2(results,t1vals,t2vals,t1list,t2list, ...
        condition,snr,nmc,rmseLimits,gainLimits,out)
    assert(numel(rmseLimits)==2 && all(isfinite(rmseLimits)) && ...
        rmseLimits(1)>=0 && rmseLimits(2)>rmseLimits(1),'Invalid Figure 2 nRMSE limits.');
    assert(numel(gainLimits)==2 && all(isfinite(gainLimits)) && ...
        gainLimits(1)<0 && gainLimits(2)>0 && ...
        abs(sum(gainLimits))<1e-9,'Figure 2 gain limits must be symmetric about zero.');
    nr=numel(t2vals); nc=numel(t1vals);
    absolute=nan(nr,nc,2); gains=nan(nr,nc,2);
    for p=1:numel(t1list)
        [~,ix]=min(abs(t1vals-t1list(p)));
        [~,iy]=min(abs(t2vals-t2list(p)));
        ref=results(p,1).RMSE; opt=results(p,3).RMSE;
        for par=1:2
            absolute(iy,ix,par)=opt(par+1);
            if isfinite(ref(par+1)) && ref(par+1)>0 && isfinite(opt(par+1))
                gains(iy,ix,par)=100*(ref(par+1)-opt(par+1))/ref(par+1);
            end
        end
    end
    fig=figure('Name','Paper Figure 2: optimized SR-CPMG', ...
        'Color','w','Units','centimeters','Position',[2 2 24 23]);
    annotation(fig,'textbox',[.05 .955 .90 .035], ...
        'String',['Optimized SR-CPMG | ' condition], ...
        'FontName','Arial','FontSize',12,'FontWeight','normal', ...
        'HorizontalAlignment','center','EdgeColor','none','Interpreter','none');
    positions=[.085 .61 .33 .31; .57 .61 .33 .31; ...
               .085 .16 .33 .31; .57 .16 .33 .31];
    titles={'(a) T_1 nRMSE','(b) T_2 nRMSE', ...
        '(c) T_1 nRMSE reduction','(d) T_2 nRMSE reduction'};
    clippedCount=0;
    for panel=1:4
        par=1+mod(panel-1,2);
        if panel<=2
            data=absolute(:,:,par); limits=rmseLimits; cmap=parula(256);
            cbLabel='nRMSE (%)'; ticks=linspace(limits(1),limits(2),4);
        else
            data=gains(:,:,par); limits=gainLimits; cmap=bwr_cmap(257);
            cbLabel='Reduction (%)'; ticks=linspace(limits(1),limits(2),5);
        end
        ax=axes('Parent',fig,'Position',positions(panel,:));
        draw_heatmap(data,t1vals/1000,t2vals/1000,limits,cmap);
        set(ax,'FontName','Arial','FontSize',10,'LineWidth',.8, ...
            'TickDir','out','Box','off');
        set(findobj(ax,'Type','text'),'FontName','Arial','FontSize',8);
        title(ax,titles{panel},'FontName','Arial','FontSize',12,'FontWeight','normal');
        ax.XLabel.FontSize=11; ax.YLabel.FontSize=11;
        cb=colorbar(ax); cb.FontName='Arial'; cb.FontSize=9;
        cb.Ticks=ticks; cb.Label.String=cbLabel; cb.Label.FontSize=10;
        % 使用独立位置预留色标及标题空间，避免长标题和横轴相互覆盖。
        ax.Position=positions(panel,:);
        cb.Position=[positions(panel,1)+positions(panel,3)+.012, ...
                     positions(panel,2),.014,positions(panel,4)];
        clippedCount=clippedCount+nnz(isfinite(data) & ...
            (data<limits(1) | data>limits(2)));
    end
    annotation(fig,'textbox',[.06 .012 .88 .065], ...
        'String',{sprintf('Base SNR = %g; %d Monte Carlo trials per truth and method.',snr,nmc), ...
        'Reduction = 100 x (IR+CPMG - optimized SR-CPMG) / IR+CPMG; positive favors SR-CPMG.', ...
        'Gray: not evaluated / unavailable. *: value outside the displayed color range.'}, ...
        'FontName','Arial','FontSize',8,'HorizontalAlignment','center', ...
        'EdgeColor','none','Interpreter','none');
    if clippedCount>0
        warning('Figure2:ColorRange', ...
            '%d Figure 2 cells exceed the color range; exact values are retained and marked *.',clippedCount);
    end
    drawnow;
    base=fullfile(out,'Figure2_paper');
    exportgraphics(fig,[base '.png'],'Resolution',600,'BackgroundColor','white');
    exportgraphics(fig,[base '.pdf'],'ContentType','vector','BackgroundColor','white');
    savefig(fig,[base '.fig']);
    % 保存图2的精确数值与色标，不依赖图内四舍五入后的标签。
    save(fullfile(out,'Figure2_paper_data.mat'),'absolute','gains', ...
        't1vals','t2vals','condition','snr','nmc','rmseLimits','gainLimits');
end

function draw_heatmap(M,xvals,yvals,lims,cmap)
    [nr,nc]=size(M);
    h=imagesc(1:nc,1:nr,M); set(gca,'YDir','normal');
    set(gca,'Color',[0.92 0.92 0.92]);
    set(h,'AlphaData',double(isfinite(M)));
    colormap(gca,cmap); caxis(lims);
    set(gca,'XTick',1:nc,'XTickLabel',compose('%.2f',xvals), ...
        'YTick',1:nr,'YTickLabel',compose('%.2f',yvals));
    xtickangle(45); xlabel('True T_1 (s)'); ylabel('True T_2 (s)');
    axis square; box on; set(gca,'FontSize',8,'TickDir','in');
    hold on;
    for ix=1:nc
        for iy=1:nr
            if ~isfinite(M(iy,ix)); continue; end
            v=M(iy,ix);
            ci=1+round(max(0,min(1,(v-lims(1))/(lims(2)-lims(1))))*(size(cmap,1)-1));
            rgb=cmap(ci,:);
            if dot(rgb,[.299 .587 .114])<.48, ink='w'; else, ink='k'; end
            ink='k';
            if abs(v)<.05, displayValue=0; else, displayValue=v; end
            label=sprintf('%.1f',displayValue);
            if v<lims(1) || v>lims(2), label=[label '*']; end
            text(ix,iy,label,'HorizontalAlignment','center', ...
                'FontSize',7,'Color',ink,'Interpreter','none');
        end
    end
    hold off;
end

function cmap=bwr_cmap(n)
    nn=floor(n/2);
    blue=[0.18 0.38 0.68]; white=[1 1 1]; red=[0.75 0.20 0.18];
    cmap=[linspace(blue(1),white(1),nn)', ...
          linspace(blue(2),white(2),nn)', ...
          linspace(blue(3),white(3),nn)'; ...
          linspace(white(1),red(1),n-nn)', ...
          linspace(white(2),red(2),n-nn)', ...
          linspace(white(3),red(3),n-nn)'];
end

% 修改：返回 figure 句柄
function fig = plot_scatter3(results,T1_list,T2_list,method_names,fig_title)
    n=numel(T1_list); ncols=3; nrows=ceil(n/3);
    colors=[0.89 0.47 0.18;0.24 0.66 0.49;0.13 0.44 0.76];
    fig = figure('Color','w','Name',fig_title,'Position',[50 40 1450 360*nrows]);
    tiledlayout(nrows,ncols,'TileSpacing','compact','Padding','compact');
    for p=1:n
        nexttile; hold on;
        for m=1:3
            e=results(p,m).Estimates;
            scatter(e(:,2)*1000,e(:,3)*1000,9,colors(m,:), ...
                'filled','MarkerFaceAlpha',0.2,'MarkerEdgeAlpha',0.2);
        end
        xline(T1_list(p),'k:','HandleVisibility','off');
        yline(T2_list(p),'k:','HandleVisibility','off');
        plot(T1_list(p),T2_list(p),'kp','MarkerSize',11, ...
            'MarkerFaceColor',[1 0.9 0.1]);
        title(sprintf('P%d | True T1=%.0f, T2=%.0f ms',p,T1_list(p),T2_list(p)), ...
            'FontSize',9);
        xlabel('Estimated T_1 (ms)'); ylabel('Estimated T_2 (ms)');
        grid on; box on;
        if p==1; legend([method_names,{'True'}],'Location','best'); end
        hold off;
    end
    sgtitle(fig_title,'FontWeight','bold');
end

function print_metrics(results,T1_list,T2_list,method_names,header)
    fprintf('\n========== %s ==========\n',header);
    for p=1:numel(T1_list)
        fprintf('P%d (true T1=%.1f, true T2=%.1f ms)\n',p,T1_list(p),T2_list(p));
        for m=1:3
            r=results(p,m);
            fprintf(' %-18s | T1 RMSE=%6.2f%% Bias=%+6.2f%% SD=%6.2f%% | T2 RMSE=%6.2f%% Bias=%+6.2f%% SD=%6.2f%%\n', ...
                method_names{m},r.RMSE(2),r.Bias(2),r.SD(2), ...
                r.RMSE(3),r.Bias(3),r.SD(3));
            if m>1
                fprintf('  Fitted A_SR: mean=%.4f, SD=%.4f, min=%.4f, max=%.4f\n', ...
                    mean(r.Estimates(:,4),'omitnan'), ...
                    std(r.Estimates(:,4),'omitnan'), ...
                    min(r.Estimates(:,4)),max(r.Estimates(:,4)));
            end
        end
    end
end

function plot_one_supp_figure(results, T1_values, T2_values, T1_list, T2_list, ...
        metricName, figTag, figureTitle, methodNames, conditionStr, SNR, N_MC, ...
        manualLimits, showNumbers, outputDir)

    nT1 = numel(T1_values);
    nT2 = numel(T2_values);
    nMethods = 3;

    % M{m,par}: method m, parameter par (1=T1, 2=T2)
    M = cell(nMethods,2);
    for m = 1:nMethods
        for par = 1:2
            M{m,par} = nan(nT2, nT1);
        end
    end

    % Fill maps from results structure
    for p = 1:numel(T1_list)
        [~,ix] = min(abs(T1_values - T1_list(p)));
        [~,iy] = min(abs(T2_values - T2_list(p)));
        for m = 1:nMethods
            vec = results(p,m).(metricName);   % [amp, T1, T2, A]
            M{m,1}(iy,ix) = vec(2);
            M{m,2}(iy,ix) = vec(3);
        end
    end

    % Common color range
    vals = [];
    for rr = 1:3
        for cc = 1:2
            tmp = M{rr,cc};
            vals = [vals; tmp(isfinite(tmp))]; %#ok<AGROW>
        end
    end
    if isempty(vals), vals = 0; end
    if isempty(manualLimits)
        if strcmp(metricName,'Bias')
            vmax = nice_upper_bound(max(abs(vals)));
            commonLimits = [-vmax, vmax];
        else
            vmax = nice_upper_bound(max(vals));
            commonLimits = [0, vmax];
        end
    else
        if iscell(manualLimits)
            both = [manualLimits{1}(:); manualLimits{2}(:)];
            if strcmp(metricName,'Bias')
                bound = max(abs(both)); commonLimits = [-bound bound];
            else
                commonLimits = [min(both) max(both)];
            end
        else
            commonLimits = manualLimits;
        end
    end
    assert(isnumeric(commonLimits) && numel(commonLimits)==2 && ...
        all(isfinite(commonLimits)) && commonLimits(2)>commonLimits(1), ...
        'Invalid common color limits.');
    if strcmp(metricName,'Bias')
        bound = max(abs(commonLimits));
        commonLimits = [-bound bound];
    end

    % Colormap
    if strcmp(metricName,'Bias')
        cmap = supp_bwr_cmap(257);
        cbarLabel = 'Bias (%)';
    elseif strcmp(metricName,'RMSE')
        cmap = parula(256);
        cbarLabel = 'nRMSE (%)';
    else
        cmap = parula(256);
        cbarLabel = 'SD (%)';
    end

    % Figure canvas
    fig = figure('Color','w', 'Name', figTag, ...
        'Units','centimeters', 'Position',[2 2 18.5 25], ...
        'Renderer','painters');

    % Layout parameters
    left   = [0.13 0.52];      
    bottom = [0.72 0.42 0.12]; 
    w = 0.32;                  
    h = 0.23;                  

    % Column headers
    annotation(fig,'textbox',[left(1) 0.962 w 0.025], 'String','T_1', ...
        'Interpreter','tex', 'FontName','Arial', 'FontSize',14, ...
        'FontWeight','bold', 'HorizontalAlignment','center', 'EdgeColor','none');
    annotation(fig,'textbox',[left(2) 0.962 w 0.025], 'String','T_2', ...
        'Interpreter','tex', 'FontName','Arial', 'FontSize',14, ...
        'FontWeight','bold', 'HorizontalAlignment','center', 'EdgeColor','none');

    % Row labels = method names
    for r = 1:3
        annotation(fig,'textbox',[0.02 bottom(r)+h/2-0.03 0.08 0.06], ...
            'String', methodNames{r}, 'EdgeColor','none', ...
            'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
            'FontName','Arial', 'FontSize',10.5, 'FontWeight','bold', ...
            'Rotation',90);
    end

    % Main figure title
    if ~isempty(figureTitle)
        annotation(fig,'textbox',[0.08 0.935 0.80 0.022], ...
            'String', figureTitle, 'EdgeColor','none', ...
            'HorizontalAlignment','left', 'FontName','Arial', ...
            'FontSize',11.5, 'FontWeight','bold');
    end

    panelTags = {'(a)','(b)','(c)','(d)','(e)','(f)'};
    panelIdx = 0;
    
    % 用于单个子图保存的完整标签
    paramNames = {'T1', 'T2'};

    for r = 1:3
        for c = 1:2
            panelIdx = panelIdx + 1;
            ax = axes('Parent',fig, 'Units','normalized', ...
                'Position',[left(c) bottom(r) w h], ...
                'Color',[0.92 0.92 0.92], 'Layer','top');

            draw_heatmap_vector(ax, M{r,c}, T1_values/1000, T2_values/1000, ...
                commonLimits, cmap, showNumbers);

            set(ax,'FontName','Arial','FontSize',8.8,'LineWidth',0.4, ...
                'TickDir','in','Box','on');

            if c == 1
                ylabel(ax,'True T_2 (s)','FontSize',9.5);
            else
                ax.YTickLabel = [];
            end

            if r == 3
                xlabel(ax,'True T_1 (s)','FontSize',9.5);
            else
                ax.XTickLabel = [];
            end

            text(ax,0.015,0.98,panelTags{panelIdx}, 'Units','normalized', ...
                'VerticalAlignment','top', 'HorizontalAlignment','left', ...
                'FontWeight','bold', 'FontSize',11, 'Color','k', ...
                'BackgroundColor','w', 'Margin',1.5);
                
            % ==================== 核心新增：单独保存子图 ====================
            if ~isempty(figTag)
                fig_single = figure('Color','w', 'Units','centimeters', 'Position', [2 2 8 7], 'Renderer','painters');
                
                % 只复制一次坐标轴，避免出现重叠的两套坐标轴
                ax_single = copyobj(ax, fig_single);
                set(ax_single, ...
                    'Units','normalized', ...
                    'Position',[0.08 0.08 0.84 0.84], ...
                    'XTickLabel',{}, ...
                    'YTickLabel',{}, ...
                    'TickDir','in', ...
                    'Box','on');

                % 删除坐标轴名称（不删除热图内部的数值）
                xlabel(ax_single, '');
                ylabel(ax_single, '');
                title(ax_single, '');

                % 不创建 colorbar；若复制对象附带 colorbar，则清除
                cb_existing = findall(fig_single, 'Type', 'ColorBar');
                if ~isempty(cb_existing)
                    delete(cb_existing);
                end

                % ================= 保存独立子图 =================
                
                % 只处理文件名，不修改文件夹路径
                fileName = sprintf('%s_%s_%s', ...
                    figTag, methodNames{r}, paramNames{c});
                
                % 替换文件名中的空格
                fileName = strrep(fileName, ' ', '_');
                
                % 拼接完整输出路径
                subBaseName = fullfile(outputDir, fileName);
                
                % 确保输出文件夹存在
                if ~exist(outputDir, 'dir')
                    mkdir(outputDir);
                end
                
                % 保存 PNG
                exportgraphics(fig_single, [subBaseName '.png'], ...
                    'Resolution', 600, ...
                    'BackgroundColor', 'white');
                
                close(fig_single);
            end
            % ================================================================
            
        end
    end

    % One colorbar per ROW for the main big figure
    for r = 1:3
        axcb = axes('Parent',fig, 'Units','normalized', ...
            'Position',[0.905 bottom(r) 0.001 h], 'Visible','off');
        colormap(axcb,cmap);
        caxis(axcb,commonLimits);
        cb = colorbar(axcb,'eastoutside');
        cb.Units = 'normalized';
        cb.Position = [0.905 bottom(r) 0.017 h];
        cb.Label.String = cbarLabel;
        cb.FontSize = 9;
        cb.Ticks = make_ticks(commonLimits, strcmp(metricName,'Bias'));
    end

    % Footer note
    annotation(fig,'textbox',[0.12 0.015 0.76 0.026], ...
        'String', sprintf('%s  |  SNR = %g  |  MC = %d / point', conditionStr, SNR, N_MC), ...
        'Interpreter','none', 'HorizontalAlignment','center', ...
        'EdgeColor','none', 'FontName','Arial', 'FontSize',8.5);

    drawnow;

    % 保存主大图
    if ~isempty(figTag)
        baseName = fullfile(outputDir, figTag);
        exportgraphics(fig, [baseName '.png'], 'Resolution',600, 'BackgroundColor','white');
        exportgraphics(fig, [baseName '.pdf'], 'ContentType','vector', 'BackgroundColor','white');
        savefig(fig, [baseName '.fig']);

        % Save source numeric maps for checking
        save([baseName '_data.mat'], 'M', 'commonLimits', 'metricName', 'methodNames', ...
            'T1_values', 'T2_values', 'T1_list', 'T2_list', 'conditionStr', 'SNR', 'N_MC');

        fprintf('%s saved. All three row colorbars: [%g, %g]\n', ...
            figTag, commonLimits(1), commonLimits(2));
    end
end

function draw_heatmap_vector(ax, M, xvals, yvals, lims, cmap, showNumbers)
    [nr,nc] = size(M);
    hold(ax,'on');
    for iy = 1:nr
        for ix = 1:nc
            v = M(iy,ix);
            if ~isfinite(v)
                continue;
            end
            f = (v - lims(1)) / (lims(2) - lims(1));
            f = max(0, min(1, f));
            ci = 1 + round(f*(size(cmap,1)-1));
            faceCol = cmap(ci,:);

            patch(ax, [ix-0.5 ix+0.5 ix+0.5 ix-0.5], ...
                      [iy-0.5 iy-0.5 iy+0.5 iy+0.5], faceCol, ...
                      'EdgeColor','none', 'HandleVisibility','off');

            if showNumbers
                % Choose white or black text depending on background brightness
                lum = 0.2126*faceCol(1) + 0.7152*faceCol(2) + 0.0722*faceCol(3);
                % if lum < 0.55
                    tcol = [1 1 1];
                % else
                    tcol = [0 0 0];
                % end
                text(ax, ix, iy, sprintf('%.1f', v), ...
                    'HorizontalAlignment','center', 'VerticalAlignment','middle', ...
                    'FontSize',5.5, 'FontName','Arial', 'Color', tcol, ...
                    'Clipping','on');
            end
        end
    end

    xidx = unique(round(linspace(1,nc,5)));
    yidx = unique(round(linspace(1,nr,5)));

    set(ax, 'XLim',[0.5 nc+0.5], 'YLim',[0.5 nr+0.5], ...
        'XTick',xidx, 'XTickLabel',compose('%.1f', xvals(xidx)), ...
        'YTick',yidx, 'YTickLabel',compose('%.1f', yvals(yidx)), ...
        'YDir','normal');
    axis(ax,'normal');
    colormap(ax, cmap);
    caxis(ax, lims);
    hold(ax,'off');
end

function vmax = nice_upper_bound(v)
    if ~isfinite(v) || v <= 0
        vmax = 1;
        return;
    end
    if v <= 2
        step = 0.5;
    elseif v <= 5
        step = 1;
    elseif v <= 10
        step = 2;
    elseif v <= 20
        step = 5;
    elseif v <= 50
        step = 10;
    else
        step = 20;
    end
    vmax = ceil(v/step) * step;
end

function ticks = make_ticks(lims, isDiverging)
    if isDiverging
        nTicks = 5;
    else
        nTicks = 4;
    end

    span = lims(2) - lims(1);
    candidates = [1 2 5 10 20 25 50 100 200 250 500 1000];

    bestStep = candidates(end);
    bestErr  = inf;
    for k = 1:numel(candidates)
        s = candidates(k);
        n = span / s;                
        err = abs(n - (nTicks-1));   
        if err < bestErr
            bestErr = err;
            bestStep = s;
        end
    end
    step = bestStep;

    if isDiverging
        vmax = max(abs(lims));
        vmax = ceil(vmax/step)*step;          
        ticks = -vmax:step:vmax;
    else
        lo = floor(lims(1)/step)*step;
        hi = ceil(lims(2)/step)*step;
        ticks = lo:step:hi;
    end
end

function cmap = supp_bwr_cmap(n)
    nn = floor(n/2);
    blue  = [0.18 0.38 0.68];
    white = [1 1 1];
    red   = [0.82 0.20 0.18];

    cmap = [linspace(blue(1),white(1),nn)', ...
            linspace(blue(2),white(2),nn)', ...
            linspace(blue(3),white(3),nn)'; ...
            linspace(white(1),red(1),n-nn)', ...
            linspace(white(2),red(2),n-nn)', ...
            linspace(white(3),red(3),n-nn)'];
end

function [resultFile,kind] = findMatchingMCCache(explicitFile,forceRecompute,cacheRoot,scriptDir,config,legacyExpected)
    resultFile=''; kind='';
    if forceRecompute, return; end
    if ~isempty(explicitFile)
        assert(isfile(explicitFile),'Saved MC file not found: %s',explicitFile);
        [ok,kind,reason]=compatibleMCCache(explicitFile,config,legacyExpected);
        assert(ok,'Saved results do not match current settings: %s',reason);
        resultFile=char(explicitFile);
    else
        searchRoots=unique({cacheRoot,scriptDir,pwd,fileparts(scriptDir)},'stable');
        files={}; dates=[];
        for r=1:numel(searchRoots)
            if ~isfolder(searchRoots{r}), continue; end
            entries=dir(fullfile(searchRoots{r},'**','Monte_Carlo_results.mat'));
            for j=1:numel(entries)
                candidate=fullfile(entries(j).folder,entries(j).name);
                if any(strcmp(files,candidate)), continue; end
                files{end+1}=candidate; dates(end+1)=entries(j).datenum; %#ok<AGROW>
            end
        end
        [~,order]=sort(dates,'descend');
        for j=order
            [ok,candidateKind,~]=compatibleMCCache(files{j},config,legacyExpected);
            if ok
                resultFile=files{j};kind=candidateKind;break;
            end
        end
    end
    if strcmp(kind,'legacy')
        warning('MC:LegacyResults', ...
            ['Using an older MAT file after matching its stored numerical settings. ' ...
             'That file does not record the solver source or random seed; ' ...
             'its original provenance is not newly verified.']);
    end
end

function [ok,kind,reason] = compatibleMCCache(file,config,legacyExpected)
    ok=false;kind='';reason='';
    try
        info=whos('-file',file); names={info.name};
        if ~ismember('results_base',names) || ...
                (config.do_equal_time_MC && ~ismember('results_equal',names))
            reason='Missing saved result arrays.';return;
        end
        if ismember('cache_config',names)
            if ~ismember('is_complete',names)
                reason='The saved run has no completion flag.';return;
            end
            H=load(file,'cache_config','is_complete');
            if ~isequal(H.is_complete,true)
                reason='The saved run is incomplete.';return;
            end
            if ~isequaln(H.cache_config,config)
                reason='Sampling, simulation, fitting, seed or numerical engine differs.';return;
            end
            kind='cached';
        else
            fields=fieldnames(legacyExpected);
            missing=fields(~ismember(fields,names));
            if ~isempty(missing)
                reason=['Older file lacks settings: ' strjoin(missing,', ')];return;
            end
            H=load(file,fields{:});
            for i=1:numel(fields)
                field=fields{i};
                if ~isequaln(H.(field),legacyExpected.(field))
                    reason=['Different saved setting: ' field];return;
                end
            end
            kind='legacy';
        end
        ok=true;
    catch ME
        reason=['Cannot inspect saved file: ' ME.message];
    end
end

function validateMCResults(results,nTruth,nMC,label)
    required={'Bias','SD','RMSE','Estimates'};
    assert(isstruct(results) && isequal(size(results),[nTruth,3]) && ...
        all(isfield(results,required)), ...
        'Incomplete or incompatible %s result array.',label);
    for p=1:nTruth
        for m=1:3
            E=results(p,m).Estimates;
            assert(isequal(size(E),[nMC,4]), ...
                'Wrong number of trials in %s results, truth %d, method %d.',label,p,m);
            relax=E(:,2:3);
            assert(all(isfinite(relax(:))) && all(relax(:)>0), ...
                'Invalid relaxation estimates in %s results, truth %d, method %d.',label,p,m);
            for field={'Bias','SD','RMSE'}
                values=results(p,m).(field{1});
                assert(isnumeric(values) && numel(values)==4 && ...
                    all(isfinite(values(2:3))), ...
                    'Missing metrics in %s results, truth %d, method %d.',label,p,m);
            end
        end
    end
end
