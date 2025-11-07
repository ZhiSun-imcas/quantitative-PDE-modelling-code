clear; clc;
%%
n = 2;
K = 2;
L = 1.0;          % 参考长度
D = 0.1;          % 扩散系数
V = 1;          % x=0处生成速率
W_SD = 1;
W_SN = 0;          % 降解速率常数 
T_final = 96;     % 模拟总时间
dx = 0.1;        % 空间步长
dt = 0.01;     % 时间步长，满足稳定性条件 dt <= dx^2/(2*D)
beta = 0.0000001;
gamma = 0.05;
alpha = 1;

%%
Para_ini = [n, K, D, V, W_SD, beta, gamma, alpha];
options = optimoptions('fmincon', 'Display','iter',"PlotFcns", @optimplotfval);
A = [];
b = [];
Aeq = [];
beq = [];
lb = [1, 1, 1e-5, 1e-2, 1e-2, 1e-10, 1e-10, 1e-4];
ub = [6, 50, 10, 100, 100, 1e-5, 1, 100];
% ub = [];
[Fitted_para] = fmincon(@FittingFunc, Para_ini, A, b, Aeq, beq, lb, ub, [], options);

% 直接写入 CSV
writematrix(Fitted_para, 'Fitted_para.csv');
%%
n = Fitted_para(1);
K = Fitted_para(2);
L = 1.0;          % 参考长度
D = Fitted_para(3);          % 扩散系数
V = Fitted_para(4);          % x=0处生成速率
W_SD = Fitted_para(5);
W_SN = 0;          % 降解速率常数 
T_final = 96;     % 模拟总时间
dx = 0.1;        % 空间步长
dt = 0.01;     % 时间步长，满足稳定性条件 dt <= dx^2/(2*D)
beta = Fitted_para(6);
gamma = Fitted_para(7);
alpha = Fitted_para(8);

%% SD
[P_save, R_save, time_save, x, idx_region1] = ADF_Generator(...
    n, K, L, D, V, W_SD, T_final, dx, dt, beta, gamma, alpha);

%% 结果可视化 - 共输出4张图
% 图1：P的时空分布
figure();
[X, T] = meshgrid(x, time_save);
surf(X, T, P_save, 'EdgeColor', 'none');
shading interp;
colorbar;
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('Time', 'FontSize', 12);
zlabel('P Concentration', 'FontSize', 12);
title('Spatiotemporal Dynamics of P', 'FontSize', 14);
view(2);
xlim([0 1]);  % 聚焦[0, L]区域
colormap jet;

% 图2：P在最终时间步的空间分布
figure();
plot(x, P_save(end, :), 'b', 'LineWidth', 2);
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('P Concentration', 'FontSize', 12);
title('Final Spatial Distribution of P', 'FontSize', 14);
grid on;
hold on;

% 标记区域边界
line([L, L], [0, max(P_save,[], 'all')], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
line([0.25+L, 0.25+L], [0, max(P_save,[], 'all')], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
text(0.5*L, 0.8*max(P_save,[], 'all'), 'Developmental Field', 'HorizontalAlignment', 'center');
text(0.125+L, 0.7*max(P_save,[], 'all'), 'Signal Decay Zone', 'HorizontalAlignment', 'center');
xlim([0 2.5*L]);  % 显示关键区域

% 图3：R的时空分布（仅[0,L]区域）
figure();
% 截取[0,L]区域的时空数据
R_region = R_save(:, idx_region1);
x_region = x(idx_region1);

[Xr, Tr] = meshgrid(x_region, time_save);
surf(Xr, Tr, R_region, 'EdgeColor', 'none');
shading interp;
colorbar;
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('Time', 'FontSize', 12);
zlabel('R Concentration', 'FontSize', 12);
title('Spatiotemporal Dynamics of R (0≤x≤L)', 'FontSize', 14);
view(2);
colormap jet;
xlim([0 L]);

% 图4：R在最终时间步的空间分布（仅[0,L]区域）
figure();
plot(x_region, R_save(end, idx_region1), 'r', 'LineWidth', 2);
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('R Concentration', 'FontSize', 12);
title('Final Spatial Distribution of R (0≤x≤L)', 'FontSize', 14);
grid on;
hold on;

% 标记关键位置
plot(L, R_save(end, idx_region1(end)), 'ko', 'MarkerSize', 8, 'LineWidth', 2);
text(L, 0.8*max(R_save(end, :)), 'x = L', 'FontSize', 12);
xlim([0 L]);
ylim([0 max(R_region, [], 'all')]);

%% SN
[P_save, R_save, time_save, x, idx_region1] = ADF_Generator(...
    n, K, L, D, V, W_SN, T_final, dx, dt, beta, gamma, alpha);

%% 结果可视化 - 共输出4张图
% 图1：P的时空分布
figure();
[X, T] = meshgrid(x, time_save);
surf(X, T, P_save, 'EdgeColor', 'none');
shading interp;
colorbar;
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('Time', 'FontSize', 12);
zlabel('P Concentration', 'FontSize', 12);
title('Spatiotemporal Dynamics of P', 'FontSize', 14);
view(2);
xlim([0 1]);  % 聚焦[0, L]区域
colormap jet;

% 图2：P在最终时间步的空间分布
figure();
plot(x, P_save(end, :), 'b', 'LineWidth', 2);
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('P Concentration', 'FontSize', 12);
title('Final Spatial Distribution of P', 'FontSize', 14);
grid on;
hold on;

% 标记区域边界
line([L, L], [0, max(P_save,[], 'all')], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
line([0.25+L, 0.25+L], [0, max(P_save,[], 'all')], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
text(0.5*L, 0.8*max(P_save,[], 'all'), 'Developmental Field', 'HorizontalAlignment', 'center');
text(0.125+L, 0.7*max(P_save,[], 'all'), 'Signal Decay Zone', 'HorizontalAlignment', 'center');
xlim([0 2.5*L]);  % 显示关键区域

% 图3：R的时空分布（仅[0,L]区域）
figure();
% 截取[0,L]区域的时空数据
R_region = R_save(:, idx_region1);
x_region = x(idx_region1);

[Xr, Tr] = meshgrid(x_region, time_save);
surf(Xr, Tr, R_region, 'EdgeColor', 'none');
shading interp;
colorbar;
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('Time', 'FontSize', 12);
zlabel('R Concentration', 'FontSize', 12);
title('Spatiotemporal Dynamics of R (0≤x≤L)', 'FontSize', 14);
view(2);
colormap jet;
xlim([0 L]);

% 图4：R在最终时间步的空间分布（仅[0,L]区域）
figure();
plot(x_region, R_save(end, idx_region1), 'r', 'LineWidth', 2);
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('R Concentration', 'FontSize', 12);
title('Final Spatial Distribution of R (0≤x≤L)', 'FontSize', 14);
grid on;
hold on;

% 标记关键位置
plot(L, R_save(end, idx_region1(end)), 'ko', 'MarkerSize', 8, 'LineWidth', 2);
text(L, 0.8*max(R_save(end, :)), 'x = L', 'FontSize', 12);
xlim([0 L]);
ylim([0 max(R_region, [], 'all')]);

%%
function loss = FittingFunc(Para)
    SD_exp = ...
        [20.76072593	20.7643284	20.39944691	20.15982222	20.23654321	20.06781481	20.50804198	19.99539259	20.79942222
        22.0016716	21.51197778	21.48894568	21.35096296	20.65083951	21.18984198	20.2576642	20.82515309	20.55266914
        24.22991605	23.24938025	22.82574815	22.04471358	21.00146667	21.27031111	20.3076	20.6853358	20.32304198
        27.34110333	25.7098321	24.58266667	22.66663951	21.33100988	21.31891852	20.30550123	20.53115062	20.03519506
        30.92164667	28.62340667	26.35029	23.36915667	21.12498333	20.93256	19.89761667	20.09010667	19.65442];

    SN_exp = ...
        [20.07687626	20.13150253	20.2195404	20.04707071	19.87367424	20.16420707	20.58806566	20.33053788	20.89411364
        24.08644949	24.3312298	24.22225253	23.73152273	23.40692677	23.53837879	23.70901263	23.22498232	24.0655404
        31.62083333	31.56509343	31.30369697	30.63824747	29.91150253	29.98888636	30.25240152	28.87346212	29.70011616
        38.3992197	38.69906061	37.97528535	37.17226263	35.93194192	36.19372727	36.18803535	34.16664141	34.77960859
        43.48065909	43.97180556	43.32663889	42.97163889	41.86369192	42.61744192	42.68552778	40.17673485	40.63083333];

    Weight_matrix = [...
        1  1   1   1   1   1   1   1   1
        20  10   10   5   1   1   1   1   10
        20  10   5   1   1   1   1   1   10
        1  1   1   1   1   1   1   1   20
        30  20   10   5   1   1   1   1   20
        ];

    n = Para(1);
    K = Para(2);
    L = 1.0;          % 参考长度
    D = Para(3);          % 扩散系数
    V = Para(4);          % x=0处生成速率
    W_SD = Para(5);
    W_SN = 0;          % 降解速率常数 
    T_final = 96;     % 模拟总时间
    dx = 0.1*L;        % 空间步长
    dt = 0.01;     % 时间步长，满足稳定性条件 dt <= dx^2/(2*D)
    beta = Para(6);
    gamma = Para(7);
    alpha = Para(8);

    [~, R_save, ~, ~, ~] = ADF_Generator(...
        n, K, L, D, V, W_SD, T_final, dx, dt, beta, gamma, alpha);
    SD_simu = R_save([97, 121, 145, 169, 193], 2:10)+20.282;

    [~, R_save, ~, ~, ~] = ADF_Generator(...
        n, K, L, D, V, W_SN, T_final, dx, dt, beta, gamma, alpha);
    SN_simu = R_save([97, 121, 145, 169, 193], 2:10)+20.282;

    loss = sum(abs((SD_exp-SD_simu)).*Weight_matrix, "all")+sum(abs((SN_exp-SN_simu)).*2.5, "all");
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
    idx_region2 = find(x > L & x <= 1.25*L);   % (L, 1.25L]: 扩散+降解
    idx_region3 = find(x > 1.25*L);            % (1.25L, 10L]: 纯扩散
    
    % 初始条件: P(x,0) = 0
    P = zeros(1, N);
    R = zeros(1, N);    % R初值为0
    
    % 用于存储解的矩阵
    save_interval = 50;  % 保存解的间隔步数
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
            diffusion = D * (P_old(i+1) - 2*P_old(i) + P_old(i-1)) / dx^2;
            
            % 根据区域添加降解项
            if any(i == idx_region2)  % 区域2：扩散 + 降解
                degradation = -W * P_old(i);
                P(i) = P_old(i) + dt * (diffusion + degradation);
            else  % 区域1和3：只考虑扩散
                P(i) = P_old(i) + dt * diffusion;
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
        for i = idx_region1
            if T_current >= 48
                term = P(i)^n;
                R(i) = a * (term / (term + K^n)) + b + R_old(i)*(1-g);
            else
                R(i) = 0;  % T<48时保持为0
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

%%
function [c, ceq] = nlcon(Para_ini)
    c = [Para_ini(3) - Para_ini(4), ...
        Para_ini(3) - Para_ini(5)];
    ceq = [];
end