clear; clc;

% 初始化存储ERD50的数组
ERD50_SD_L = zeros(1,3);  % 用于存储不同L扰动下的SD模式K值
ERD50_SN_L = zeros(1,3);  % 用于存储不同L扰动下的SN模式K值
ERD50_SD_D = zeros(1,3);  % 用于存储不同D扰动下的SD模式K值
ERD50_SN_D = zeros(1,3);  % 用于存储不同D扰动下的SN模式K值
ERD50_SD_W = zeros(1,3);  % 用于存储不同W_SD扰动下的SD模式K值
ERD50_SN_W = zeros(1,3);  % 用于存储不同W_SD扰动下的SN模式K值

% 读取Fitted_para.csv数据
Fitted_para = readmatrix('Fitted_para.csv');  % 确保文件在当前目录或指定路径

% 变量赋值
n = Fitted_para(1);        % Hill系数
K = Fitted_para(2);        % 半最大浓度
L_default = 1.0;                   % 参考长度
D_default = Fitted_para(3);        % 扩散系数
V = Fitted_para(4);        % 生成速率
W_SD_default = Fitted_para(5);     % 降解速率常数（空间依赖）
W_SN = 0;                  % 降解速率常数（空间非依赖设为0） 
T_final = 96;              % 模拟总时间（小时）
dx = 0.1;                 % 空间步长
dt = 0.01;               % 时间步长（满足稳定性条件 dt <= dx^2/(2*D)）
beta = Fitted_para(6);
gamma = Fitted_para(7);
alpha = Fitted_para(8);

% 定义扰动系数
perturb_factors = [2.0, 1.0, 0.5];

% 创建Figure和子图布局
figure('Position', [100, 100, 1200, 800]);
subplot_rows = 6; % 6行：L_SD, L_SN, D_SD, D_SN, W_SD, W_SN
subplot_cols = 3; % 3列：2x, 1x, 0.5x

%% 扰动L参数
for i = 1:3
    L = perturb_factors(i) * L_default;
    dx = 0.1*L;                 % 空间步长
    if dt > dx^2/(2*D_default)
        dt = 10^(floor(log10(dx^2/(2*D_default))));               % 时间步长（满足稳定性条件 dt <= dx^2/(2*D)）
    end

    % 调用ADF_Generator进行计算
    [~, R_SD, ~, x_SD, idx_SD_region1] = ADF_Generator(...
        n, K, L, D_default, V, W_SD_default, T_final, dx, dt, beta, gamma, alpha);
    
    [~, R_SN, ~, x_SN, idx_SN_region1] = ADF_Generator(...
        n, K, L, D_default, V, W_SN, T_final, dx, dt, beta, gamma, alpha);
    
    % 归一化处理
    R_SD_norm = (R_SD(end, idx_SD_region1)) / (max(R_SD(end, idx_SD_region1)));
    R_SN_norm = R_SN(end, idx_SN_region1) / max(R_SN(end, idx_SN_region1));
    
    % 拟合希尔方程
    ERD50_SD_L(i) = fit_hill_equation(x_SD(idx_SD_region1)/L, R_SD_norm, 0);
    ERD50_SN_L(i) = fit_hill_equation(x_SN(idx_SN_region1)/L, R_SN_norm, 0);
    
    % 绘制SD结果
    subplot_index = (1-1)*3 + i; % 第1行，第i列
    subplot(subplot_rows, subplot_cols, subplot_index);
    plot(x_SD(idx_SD_region1)/L, R_SD_norm, 'b', 'LineWidth', 1.5);
    title(sprintf('L=%.1f (SD)', perturb_factors(i)), 'FontSize', 10);
    grid on;
    if i == 1
        ylabel('Norm. R Conc.', 'FontSize', 9);
    end
    
    % 绘制SN结果
    subplot_index = (2-1)*3 + i; % 第2行，第i列
    subplot(subplot_rows, subplot_cols, subplot_index);
    plot(x_SN(idx_SN_region1)/L, R_SN_norm, 'r', 'LineWidth', 1.5);
    ylim([0 1]);
    title(sprintf('L=%.1f (SN)', perturb_factors(i)), 'FontSize', 10);
    grid on;
    if i == 1
        ylabel('Norm. R Conc.', 'FontSize', 9);
    end
end

%% 扰动D参数
for i = 1:3
    D = perturb_factors(i) * D_default;
    if dt > dx^2/(2*D_default)
        dt = 10^(floor(log10(dx^2/(2*D))));               % 时间步长（满足稳定性条件 dt <= dx^2/(2*D)）
    end

    % 调用ADF_Generator进行计算
    [~, R_SD, ~, x_SD, idx_SD_region1] = ADF_Generator(...
        n, K, L_default, D, V, W_SD_default, T_final, dx, dt, beta, gamma, alpha);
    
    [~, R_SN, ~, x_SN, idx_SN_region1] = ADF_Generator(...
        n, K, L_default, D, V, W_SN, T_final, dx, dt, beta, gamma, alpha);
    
    % 归一化处理
    R_SD_norm = (R_SD(end, idx_SD_region1)) / (max(R_SD(end, idx_SD_region1)));
    R_SN_norm = R_SN(end, idx_SN_region1) / max(R_SN(end, idx_SN_region1));
    
    % 拟合希尔方程
    ERD50_SD_D(i) = fit_hill_equation(x_SD(idx_SD_region1)/L_default, R_SD_norm, 0);
    ERD50_SN_D(i) = fit_hill_equation(x_SN(idx_SN_region1)/L_default, R_SN_norm, 0);
    
    % 绘制SD结果
    subplot_index = (3-1)*3 + i; % 第3行，第i列
    subplot(subplot_rows, subplot_cols, subplot_index);
    plot(x_SD(idx_SD_region1)/L_default, R_SD_norm, 'b', 'LineWidth', 1.5);
    title(sprintf('D=%.3f (SD)', D), 'FontSize', 10);
    grid on;
    if i == 1
        ylabel('Norm. R Conc.', 'FontSize', 9);
    end
    
    % 绘制SN结果
    subplot_index = (4-1)*3 + i; % 第4行，第i列
    subplot(subplot_rows, subplot_cols, subplot_index);
    plot(x_SN(idx_SN_region1)/L_default, R_SN_norm, 'r', 'LineWidth', 1.5);
    ylim([0 1]);
    title(sprintf('D=%.3f (SN)', D), 'FontSize', 10);
    grid on;
    if i == 1
        ylabel('Norm. R Conc.', 'FontSize', 9);
    end
end

%% 扰动W_SD参数
for i = 1:3
    W_SD = perturb_factors(i) * W_SD_default;
    
    % 调用ADF_Generator进行计算
    [~, R_SD, ~, x_SD, idx_SD_region1] = ADF_Generator(...
        n, K, L_default, D_default, V, W_SD, T_final, dx, dt, beta, gamma, alpha);
    
    [~, R_SN, ~, x_SN, idx_SN_region1] = ADF_Generator(...
        n, K, L_default, D_default, V, W_SN, T_final, dx, dt, beta, gamma, alpha);
    
    % 归一化处理
    R_SD_norm = (R_SD(end, idx_SD_region1)) / (max(R_SD(end, idx_SD_region1)));
    R_SN_norm = R_SN(end, idx_SN_region1) / max(R_SN(end, idx_SN_region1));
    
    % 拟合希尔方程
    ERD50_SD_W(i) = fit_hill_equation(x_SD(idx_SD_region1)/L_default, R_SD_norm, 0);
    ERD50_SN_W(i) = fit_hill_equation(x_SN(idx_SN_region1)/L_default, R_SN_norm, 0);
    
    % 绘制SD结果
    subplot_index = (5-1)*3 + i; % 第5行，第i列
    subplot(subplot_rows, subplot_cols, subplot_index);
    plot(x_SD(idx_SD_region1)/L_default, R_SD_norm, 'b', 'LineWidth', 1.5);
    title(sprintf('W_{SD}=%.3f (SD)', W_SD), 'FontSize', 10);
    grid on;
    if i == 1
        ylabel('Norm. R Conc.', 'FontSize', 9);
    end
    xlabel('Position (x/L)', 'FontSize', 8);
    
    % 绘制SN结果
    subplot_index = (6-1)*3 + i; % 第6行，第i列
    subplot(subplot_rows, subplot_cols, subplot_index);
    plot(x_SN(idx_SN_region1)/L_default, R_SN_norm, 'r', 'LineWidth', 1.5);
        ylim([0 1]);
    title(sprintf('W_{SD}=%.3f (SN)', W_SD), 'FontSize', 10);
    grid on;
    if i == 1
        ylabel('Norm. R Conc.', 'FontSize', 9);
    end
    xlabel('Position (x/L)', 'FontSize', 8);
end

% 添加整体标题和标签
sgtitle('Spatial Distribution of Normalized R Concentration under Parameter Perturbations', 'FontSize', 12);

% 定义希尔方程拟合函数
function Khill = fit_hill_equation(x_data, R_data, D_flag)
    % 定义希尔方程模型
    hill_eqn = @(params, x) (params(1).^params(2)) ./ (params(1).^params(2) + x.^params(2));
    
    % 初始参数估计
    initial_guess = [0.5, 1.0]; % Khill初始值设为0.5，nhill初始值设为1.0
    
    % 使用lsqcurvefit进行非线性拟合
    options = optimset('Display','off');
    params_fit = lsqcurvefit(hill_eqn, initial_guess, x_data, R_data, [0,0], [1,10], options);
    
    % 返回拟合得到的Khill值
    Khill = params_fit(1);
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
        
        % if T_current >= 95.99
        %     abcd = 1
        % end
        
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