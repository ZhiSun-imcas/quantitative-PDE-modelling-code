clear; clc;

%% 初始化存储ERD50的数组结构
params = {'n', 'K', 'D', 'V', 'W_SD', 'beta', 'gamma', 'alpha', 'L'};
num_params = length(params);
perturb_factors = 10.^linspace(-1, 1, 21); % 21个扰动因子（包含原参数）

% 创建存储ERD50值的结构体
ERD50_SD = struct();
ERD50_SN = struct();
for i = 1:num_params
    ERD50_SD.(params{i}) = nan(1, 21); % 初始化为NaN
    ERD50_SN.(params{i}) = nan(1, 21); % 初始化为NaN
end

%% 读取参数和设置默认值
Fitted_para = readmatrix('Fitted_para.csv');
default_values = struct(...
    'n', Fitted_para(1), ...
    'K', Fitted_para(2), ...
    'L', 1.0, ...
    'D', Fitted_para(3), ...
    'V', Fitted_para(4), ...
    'W_SD', Fitted_para(5), ...
    'beta', Fitted_para(6), ...
    'gamma', Fitted_para(7), ...
    'alpha', Fitted_para(8));
W_SN = 0;                  % SN无降解
T_final = 96;              % 模拟总时间（小时）

%% 主循环：对每个参数进行扰动
for p_idx = 1:num_params
    param_name = params{p_idx};
    fprintf('Processing parameter: %s\n', param_name);
    
    for f_idx = 1:21
        factor = perturb_factors(f_idx);
        fprintf('  Factor: %.4f\n', factor);
        dt = 0.01;

        try
            % 复制默认值
            current_values = default_values;
            
            % 应用扰动因子
            current_values.(param_name) = default_values.(param_name) * factor;
            
            % 计算dx和dt（特别处理L和D）
            dx = 0.1 * current_values.L;
            
            % 验证并调整dt以满足稳定性条件
            dt_max = dx^2 / (2 * current_values.D);
            if dt >= dt_max
                dt = 10^(dt_max/2);
            end

            % 显示时间步长信息
            fprintf('    dt = %.6f (dt_max = %.6f)\n', dt, dt_max);
            
            % 调用ADF_Generator进行计算
            [~, R_SD, ~, x_SD, idx_SD_region1] = ADF_Generator(...
                current_values.n, ...
                current_values.K, ...
                current_values.L, ...
                current_values.D, ...
                current_values.V, ...
                current_values.W_SD, ...
                T_final, ...
                dx, ...
                dt, ...
                current_values.beta, ...
                current_values.gamma, ...
                current_values.alpha);
            
            [~, R_SN, ~, x_SN, idx_SN_region1] = ADF_Generator(...
                current_values.n, ...
                current_values.K, ...
                current_values.L, ...
                current_values.D, ...
                current_values.V, ...
                W_SN, ...  % 空间非依赖模式使用W_SN=0
                T_final, ...
                dx, ...
                dt, ...
                current_values.beta, ...
                current_values.gamma, ...
                current_values.alpha);
            
            % SD模式拟合
            try
                ERD50_SD.(param_name)(f_idx) = fit_hill_equation(...
                    x_SD(idx_SD_region1)/current_values.L, ...
                    R_SD(end, idx_SD_region1), ...
                    1);
            catch ME
                warning('SD拟合失败: param=%s, factor=%.4f, error=%s', ...
                    param_name, factor, ME.message);
                ERD50_SD.(param_name)(f_idx) = NaN;
            end
            
            % SN模式拟合
            try
                ERD50_SN.(param_name)(f_idx) = fit_hill_equation(...
                    x_SN(idx_SN_region1)/current_values.L, ...
                    R_SN(end, idx_SN_region1), ...
                    0);
            catch ME
                warning('SN拟合失败: param=%s, factor=%.4f, error=%s', ...
                    param_name, factor, ME.message);
                ERD50_SN.(param_name)(f_idx) = NaN;
            end
            
        catch ME
            % 捕获ADF_Generator或其它部分的错误
            warning('处理失败: param=%s, factor=%.4f, error=%s', ...
                param_name, factor, ME.message);
        end
    end
end

%% 输出全部ERD50值
fprintf('\n===== ERD50 Results =====\n');
for p_idx = 1:num_params
    param_name = params{p_idx};
    fprintf('\nParameter: %s\n', param_name);
    fprintf('SD values: ');
    fprintf('%.4f ', ERD50_SD.(param_name));
    fprintf('\nSN values: ');
    fprintf('%.4f ', ERD50_SN.(param_name));
    fprintf('\n');
end

% 保存结果到文件
save('ERD50_results.mat', 'ERD50_SD', 'ERD50_SN');

%% 希尔方程拟合函数
function Khill = fit_hill_equation(x_data, R_data, D_flag)
    % 检查数据有效性
    if isempty(x_data) || isempty(R_data) || all(R_data == 0) || any(isnan(R_data))
        error('无效数据: 输入为空、全零或包含NaN值');
    end
    
    % 归一化处理
    if D_flag == 1
        % SD模式：线性归一化到[0,1]
        R_min = min(R_data);
        R_max = max(R_data);
        if R_max - R_min < eps
            error('归一化失败: SD模式数据范围过小 (max-min=%.4e)', R_max - R_min);
        end
        R_norm = (R_data - R_min) / (R_max - R_min);
    else
        % SN模式：最大值归一化到[0,1]
        R_max = max(R_data);
        if R_max < eps
            error('归一化失败: SN模式最大值为零');
        end
        R_norm = R_data / R_max;
    end
    
    % 定义希尔方程模型
    hill_eqn = @(params, x) (params(1).^params(2)) ./ (params(1).^params(2) + x.^params(2));
    
    % 初始参数估计
    initial_guess = [0.5, 1.0]; % Khill初始值设为0.5，nhill初始值设为1.0
    
    % 使用lsqcurvefit进行非线性拟合
    options = optimset('Display', 'off', 'TolFun', 1e-8, 'TolX', 1e-8);
    
    try
        params_fit = lsqcurvefit(hill_eqn, initial_guess, x_data, R_norm, [0, 0.1], [1, 10], options);
        Khill = params_fit(1);
        
        % 验证拟合质量
        y_fit = hill_eqn(params_fit, x_data);
        r_squared = 1 - sum((R_norm - y_fit).^2) / sum((R_norm - mean(R_norm)).^2);
        
        if r_squared < 0.8
            warning('拟合质量差(R²=%.2f)', r_squared);
        end
        
    catch ME
        rethrow(ME); % 抛出错误给上层调用者
    end
end
%%
function [P_save, R_save, time_save, x, idx_region1] = ADF_Generator(...
    n, K, L, D, V, W, T_final, dx, dt, b, g, a)
%ADF_GENERATOR 生成形态发生素扩散模型数据
%   [P_save, R_save, time_save, x, idx_region1] = ADF_Generator(...)
%   可接受参数（带默认值）：
%       n = 10         % 希尔系数
%       K = 2.1        % 半饱和常数
%       L = 1.0        % 参考长度
%       D = 0.2        % 扩散系数
%       V = 0.3        % 生成速率
%       W = 2.0        % 降解速率常数
%       T_final = 96   % 总模拟时间
%       dx = 0.1       % 空间步长
%       dt = 0.01      % 时间步长

    % 设置默认参数值
    if nargin < 1, n = 10; end
    if nargin < 2, K = 2.1; end
    if nargin < 3, L = 1.0; end
    if nargin < 4, D = 0.2; end
    if nargin < 5, V = 0.3; end
    if nargin < 6, W = 2.0; end
    if nargin < 7, T_final = 96; end
    if nargin < 8, dx = 0.1; end
    if nargin < 9, dt = 0.01; end
    
    % 计算网格
    x = 0:dx:10*L;     % 空间网格 (0 到 10L)
    N = length(x);     % 网格点数
    nt = round(T_final / dt); % 时间步数
    
    % 区域划分索引
    idx_region1 = find(x <= L);                % [0, L]: 纯扩散
    idx_region2 = find(x > L & x <= 0.25+L);   % (L, 1.25L]: 扩散+降解
    idx_region3 = find(x > 0.25+L);            % (1.25L, 10L]: 纯扩散
    
    % 初始条件: P(x,0) = 0
    P = zeros(1, N);
    R = zeros(1, N);    % R初值为0
    
    % 用于存储解的矩阵
    save_interval = nt/T_final;  % 保存解的间隔步数
    num_saves = floor(nt / save_interval);
    P_save = zeros(num_saves+1, N);
    R_save = zeros(num_saves+1, N);
    time_save = zeros(num_saves+1, 1);
    save_count = 1;
    P_save(save_count, :) = P;
    R_save(save_count, :) = R;
    time_save(save_count) = 0;
    
    % 显式时间积分循环
    for k = 1:nt
        P_old = P; % 保存前一时间步的解
        
        % 内部点更新
        for i = 2:N-1
            % 计算扩散项
            if P_old(i+1) - 2*P_old(i) + P_old(i-1) <= 0
                P_current = 0;
            else
                P_current = P_old(i+1) - 2*P_old(i) + P_old(i-1);
            end
            
            diffusion = D * (P_current) / dx^2;
            
            % 根据区域添加降解项
            if any(i == idx_region2)  % 区域2：扩散 + 降解
                degradation = -W * P_old(i);
                P(i) = round(P_old(i) + dt * (diffusion + degradation), 2);
            else  % 区域1和3：只考虑扩散
                P(i) = round(P_old(i) + dt * diffusion, 2);
            end
        end

        % 边界条件
        P(1) = P(2) + (V * dx) / D;  % x=0: Neumann边界
        P(N) = P(N-1);                % x=2L: Neumann边界
        
        % 保存上一时间步的R值
        R_old = R_save(save_count, :);
        
        % 计算当前时间
        T_current = k * dt;
                
        % 仅在区域[0,L]计算R
        for j = idx_region1
            if T_current >= 48
                term = abs(P(j))^n;
                if abs(P(j)) > 100*K
                    temp = 1;
                else
                    temp = term / (term + K^n);
                end
                R(j) = a* temp + b + R_old(j)*(1-g);
            else
                R(j) = 0;  % T<48时保持为0
            end


        end
        
        % 保存当前时间步的结果
        if mod(k, save_interval) == 0
            save_count = save_count + 1;
            P_save(save_count, :) = P;
            R_save(save_count, :) = R;
            time_save(save_count) = k * dt;
        end
    end
end