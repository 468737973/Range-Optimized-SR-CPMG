% ================= 基于 遗传算法(GA) 的序列参数全局寻优器 (2D参数空间版) =================
close all; clear; clc;
%画图
max_T1 = 20000;
max_T2 = 10000;
Tsr_bounds = [100, max_T1*5];  % 饱和恢复时间 Tsr 的允许范围 (ms)
TE_bounds  = [100, max_T2*5];   % 回波时间 TE 的允许范围 (ms)
Tacq       = 1000;         % 采样时间 (ms)
num_select = 10;            % 每次需要生成的参数对数量
SNR_zg = 10;    
% --- 2. 目标物质先验信息 (替换为 2D 连续范围网格) ---
% 【注意】由于遗传算法需要成千上万次迭代，如果网格点太密，寻优会极其缓慢。
% 这里默认使用 15x15 的网格，在保证计算速度的前提下均匀覆盖整个区间。
% 使用对数采样 (logspace)，更好地适配指数衰减模型，平衡 GA 寻优权重
grid_res = 20; 
% logspace 的输入是指数，所以需要先取 log10

T1_range = logspace(log10(500), log10(max_T1), grid_res);
T2_range = logspace(log10(500), log10(max_T2), grid_res);
% 预筛选：生成所有符合自然物理规律 (T2 <= T1) 的网格坐标
valid_peaks = [];
for t1 = T1_range
    for t2 = T2_range
        if t2 <= t1
            valid_peaks = [valid_peaks; t1, t2];
        end
    end
end
num_peaks = size(valid_peaks, 1); % 实际需要参与评估的网格点数量


S0_true = 1000; 
A_true = 1.0;   

fprintf('\n======================================================\n');
fprintf('  CRB 序列参数 遗传算法(GA) 全局范围自动寻优启动 \n');
fprintf('  >> T1 范围: 100~5000 ms, T2 范围: 100~5000 ms\n');
fprintf('  >> 网格分辨率: %dx%d (剔除 T2>T1 的不合理点后共 %d 个计算点)\n', grid_res, grid_res, num_peaks);
fprintf('======================================================\n\n');

% --- 3. 配置遗传算法参数 ---
% 变量总数：num_select 个点，每个点2个参数 (Tsr 和 TE)
num_vars = num_select * 2; 

% 上下界约束设定
lb = repmat([Tsr_bounds(1), TE_bounds(1)], 1, num_select);
ub = repmat([Tsr_bounds(2), TE_bounds(2)], 1, num_select);

% 整数约束：要求所有的变量均为整数
intcon = 1:num_vars;

% 设定遗传算法参数选项
% 如果你的电脑算力一般，建议调小 PopulationSize (如 200~500) 以节约时间
options = optimoptions('ga', ...
    'PopulationSize', 2000, ...        % 种群大小 
    'MaxGenerations', 1500, ...         % 最大迭代代数
    'Display', 'iter', ...             % 实时显示寻优过程
    'UseParallel', true, ...           % 【推荐】开启并行计算加速 (需Parallel Computing Toolbox)
    'EliteCount', 25, ...              % 精英保留数量
    'FunctionTolerance', 1e-5);        % 停机准则

% --- 4. 运行遗传算法 ---
tic;
% 定义匿名函数作为适应度函数，将二维网格 (valid_peaks) 传给核心计算模块
fitness_fcn = @(x) calc_CRB_cost(x, num_select, valid_peaks, SNR_zg, Tacq, S0_true, A_true);

% 调用 GA
[best_x_flat, best_CRB_total] = ga(fitness_fcn, num_vars, [], [], [], [], lb, ub, [], intcon, options);
toc;

% --- 5. 解析并验证最优结果 ---
% 将一维数组还原为 Nx2 的矩阵
best_XData = reshape(best_x_flat, [2, num_select])'; 
best_XData = sortrows(best_XData, 1); % 按 Tsr 排序以便观察

% 计算单点时间与总时间 (ms)
point_times = best_XData(:, 1) + best_XData(:, 2) + Tacq;
total_time_ms = sum(point_times);
total_time_s  = total_time_ms / 1000;
mins = floor(total_time_s / 60);
secs = rem(total_time_s, 60);

fprintf('\n======================================================\n');
fprintf('  GA 寻优完成！找到的最优 %d 点序列组合为 (已按 Tsr 排序):\n', num_select);
fprintf('------------------------------------------------------------------\n');
fprintf('   索引 |   Tsr (ms)   |    TE (ms)   | 单点时间 (Tsr+TE+%d) ms\n', Tacq);
fprintf('------------------------------------------------------------------\n');
for i = 1:num_select
    fprintf('   %2d   |   %7d    |   %7d    |       %7d       \n', ...
        i, best_XData(i, 1), best_XData(i, 2), point_times(i));
end
fprintf('------------------------------------------------------------------\n');
fprintf('  >> 序列总采集时间 : %d ms (约 %.2f 秒 / %d分%.1f秒)\n', total_time_ms, total_time_s, mins, secs);
fprintf('  >> 全局网格平均误差得分 (适应度值): %.2f %%\n', best_CRB_total);
fprintf('======================================================\n');
fprintf('---------------------TSR---------------------------------------------\n');
for i = 1:num_select
    fprintf('%7d ', best_XData(i, 1));
end
fprintf('\n---------------------TE---------------------------------------------\n');
for i = 1:num_select
    fprintf('%7d ', best_XData(i, 2));
end
fprintf('\n');


% === 下方为适应度函数 (Cost Function) 定义 ===
% 注意：在 MATLAB R2016b 及以上版本，脚本文件末尾允许定义局部函数
function cost = calc_CRB_cost(x_flat, num_select, valid_peaks, SNR_zg, Tacq, S0_true, A_true)
    % 将 GA 传进来的 1D 数组转换为 Nx2 的矩阵
    XData_test = reshape(x_flat, [2, num_select])';
    
    num_peaks = size(valid_peaks, 1);
    T_seq_sec = sum(XData_test(:,1) + XData_test(:,2) + Tacq) / 1000;
    
    curr_CRB_total = 0; 
    
    for p = 1:num_peaks
        T1_true = valid_peaks(p, 1);
        T2_true = valid_peaks(p, 2);
        
        E1 = exp(-XData_test(:,1) ./ T1_true);
        E2 = exp(-XData_test(:,2) ./ T2_true);
        
        dS_dS0 = (1 - A_true .* E1) .* E2;
        dS_dT1 = -S0_true .* A_true .* E2 .* E1 .* (XData_test(:,1) ./ (T1_true^2));
        dS_dT2 = S0_true .* (1 - A_true .* E1) .* E2 .* (XData_test(:,2) ./ (T2_true^2));
        dS_dA  = -S0_true .* E1 .* E2;
        
        J = [dS_dS0, dS_dT1, dS_dT2, dS_dA];
        
        sigma = S0_true / SNR_zg; 
        FIM = (J' * J) / (sigma^2);
        
        % 使用微小正则化防止奇异矩阵报错
        CRB_mat = inv(FIM + eye(4)*1e-12); 
        
        CRB_T1_rel = (sqrt(max(0, CRB_mat(2,2))) / T1_true) * 100;
        CRB_T2_rel = (sqrt(max(0, CRB_mat(3,3))) / T2_true) * 100;
        
        if CRB_T1_rel > 1000 || CRB_T2_rel > 1000
            % 给予极大的惩罚值，让 GA 淘汰这种盲区太大的“基因”
            curr_CRB_total = curr_CRB_total + 1e6; 
        else
            time_penalty = sqrt(T_seq_sec);
            curr_CRB_total = curr_CRB_total + (CRB_T1_rel + CRB_T2_rel) * time_penalty;
        end
    end
    
    % 【关键改动】：返回的是所有有效网格点的“平均”误差惩罚，而不是单纯求和
    % 这样适应度值更具可读性（代表整个 T1-T2 平面内的单点平均极限相对误差百分比）
    cost = curr_CRB_total / num_peaks;
end