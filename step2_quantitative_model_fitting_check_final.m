clear, clc;

%%
% 读取Fitted_para.csv数据
Fitted_para = readmatrix('Fitted_para.csv');  % 确保文件在当前目录或指定路径

% 变量赋值
n = Fitted_para(1);        % Hill系数
K = Fitted_para(2);        % 半最大浓度
L = 1.0;                   % 参考长度
D = Fitted_para(3);        % 扩散系数
V = Fitted_para(4);        % 生成速率
W_SD = Fitted_para(5);     % 降解速率常数（空间依赖）
W_SN = 0;                  % 降解速率常数（空间非依赖设为0） 
T_final = 96;              % 模拟总时间（小时）
dx = 0.1;                 % 空间步长
dt = 0.01;               % 时间步长（满足稳定性条件 dt <= dx^2/(2*D)）
beta = Fitted_para(6);
gamma = Fitted_para(7);
alpha = Fitted_para(8);

% 调用ADF_Generator进行计算
[P_SD, R_SD, time_SD, x_SD, idx_SD_region1] = ADF_Generator(...
    n, K, L, D, V, W_SD, T_final, dx, dt, beta, gamma, alpha);

[P_SN, R_SN, time_SN, x_SN, idx_SN_region1] = ADF_Generator(...
    n, K, L, D, V, W_SN, T_final, dx, dt, beta, gamma, alpha);

%% SD结果可视化 - 共输出4张图
% 图1：P的时空分布
figure();
[X, T] = meshgrid(x_SD, time_SD);
surf(X, T, P_SD, 'EdgeColor', 'none');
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
plot(x_SD, P_SD(end, :), 'b', 'LineWidth', 2);
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('P Concentration', 'FontSize', 12);
title('Final Spatial Distribution of P', 'FontSize', 14);
grid on;
hold on;

% 标记区域边界
line([L, L], [0, max(P_SD,[], 'all')], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
line([0.25+L, 0.25+L], [0, max(P_SD,[], 'all')], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
text(0.5*L, max(P_SD,[], 'all'), 'Developmental Field', 'HorizontalAlignment', 'center');
text(0.125+L, 0.8*max(P_SD,[], 'all'), 'Signal Decay Zone', 'HorizontalAlignment', 'center');
xlim([0 2.5*L]);  % 显示关键区域

% 图3：R的时空分布（仅[0,L]区域）
figure();
% 截取[0,L]区域的时空数据
R_region = R_SD(:, idx_SD_region1);
x_region = x_SD(idx_SD_region1);

[Xr, Tr] = meshgrid(x_region, time_SD);
surf(Xr, Tr, R_region, 'EdgeColor', 'none');
shading interp;
colorbar;
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('Time', 'FontSize', 12);
zlabel('R Concentration', 'FontSize', 12);
title('Spatiotemporal Dynamics of R', 'FontSize', 14);
view(2);
colormap jet;
xlim([0 L]);

% % 图4：R在最终时间步的空间分布（仅[0,L]区域）
% figure();
% plot(x_region, R_SD(end, idx_SD_region1), 'r', 'LineWidth', 2);
% xlabel('Position (x/L)', 'FontSize', 12);
% ylabel('R Concentration', 'FontSize', 12);
% title('Final Spatial Distribution of R', 'FontSize', 14);
% grid on;
% hold on;
% 
% % 标记关键位置
% plot(L, R_SD(end, idx_SD_region1(end)), 'ko', 'MarkerSize', 8, 'LineWidth', 2);
% text(L, 0.8*max(R_SD(end, :)), 'x = L', 'FontSize', 12);
% xlim([0 L]);
% ylim([0 max(R_region, [], 'all')]);
% 
% 
% figure();
% % 定义要绘制的行号和对应图例
% plot_rows = [97, 121, 145, 169, 193];
% legend_labels = {'0 hr', '12 hr', '24 hr', '36 hr', '48 hr'};
% 
% % 预先计算y轴范围（包含所有选定行）
% R_region = R_SD(plot_rows, idx_region1)+20.282;  % 提取所有选定行的数据
% max_R = max(R_region, [], 'all');         % 获取全局最大值
% 
% % 绘制所有选定行的曲线
% hold on;
% for i = 1:length(plot_rows)
%     plot(x(idx_region1), R_SD(plot_rows(i), idx_region1)+20.282, 'LineWidth', 2);
% end
% hold off;
% 
% % 添加标签和样式
% xlabel('Position (x/L)', 'FontSize', 12);
% ylabel('R Concentration', 'FontSize', 12);
% title('Spatial Distribution of R at Different Time Points', 'FontSize', 14); % 更新标题更准确
% grid on;
% legend(legend_labels, 'Location', 'best');  % 添加图例
% xlim([0 L]);
% ylim([20 max_R]);  % 使用计算出的最大值
% 
%%
figure();
% 定义要绘制的行号和对应图例
plot_rows = [97, 121, 145, 169, 193];
legend_labels = {'0 hr','0 hr', '12 hr', '12 hr', '24 hr', '24 hr', '36 hr', '36 hr', '48 hr', '48 hr'};

% 实验数据
SD_exp = ...
    [20.76072593, 20.7643284, 20.39944691, 20.15982222, 20.23654321, 20.06781481, 20.50804198, 19.99539259, 20.79942222;
     22.0016716, 21.51197778, 21.48894568, 21.35096296, 20.65083951, 21.18984198, 20.2576642, 20.82515309, 20.55266914;
     24.22991605, 23.24938025, 22.82574815, 22.04471358, 21.00146667, 21.27031111, 20.3076, 20.6853358, 20.32304198;
     27.34110333, 25.7098321, 24.58266667, 22.66663951, 21.33100988, 21.31891852, 20.30550123, 20.53115062, 20.03519506;
     30.92164667, 28.62340667, 26.35029, 23.36915667, 21.12498333, 20.93256, 19.89761667, 20.09010667, 19.65442];
x_exp = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9];

% 计算y轴范围（包含模拟数据和实验数据）
sim_data = R_SD(plot_rows, idx_SD_region1) + 20.282;
max_sim = max(sim_data, [], 'all');
max_exp = max(SD_exp, [], 'all');
max_R = max([max_sim, max_exp]);

% 绘制所有选定行的曲线和实验数据点
hold on;
% 获取默认颜色顺序
colors = get(gca, 'ColorOrder');

for i = 1:length(plot_rows)
    % 绘制模拟曲线
    plot(x_SD(idx_SD_region1), R_SD(plot_rows(i), idx_SD_region1) + 20.282, ...
        'Color', colors(i,:), 'LineWidth', 2);
    
    % 绘制实验数据点
    plot(x_exp, SD_exp(i, :), 'o', ...
        'MarkerEdgeColor', colors(i,:), ...
        'MarkerFaceColor', 'none', ...
        'LineWidth', 1.5, ...
        'MarkerSize', 8);
end
hold off;

% 添加标签和样式
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('R Concentration', 'FontSize', 12);
title('Spatial Distribution: Simulation vs Experiment', 'FontSize', 14);
grid on;
legend(legend_labels, 'Location', 'best');
xlim([0 L]);
ylim([20 max_R]);  % 下限设为20

%% SN结果可视化 - 共输出4张图
% 图1：P的时空分布
figure();
[X, T] = meshgrid(x_SN, time_SN);
surf(X, T, P_SN, 'EdgeColor', 'none');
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
plot(x_SN, P_SN(end, :), 'b', 'LineWidth', 2);
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('P Concentration', 'FontSize', 12);
title('Final Spatial Distribution of P', 'FontSize', 14);
grid on;
hold on;

% 标记区域边界
line([L, L], [0, max(P_SN,[], 'all')], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
line([0.25+L, 0.25+L], [0, max(P_SN,[], 'all')], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
text(0.5*L, max(P_SN,[], 'all'), 'Developmental Field', 'HorizontalAlignment', 'center');
text(0.125+L, 0.8*max(P_SN,[], 'all'), 'Signal Decay Zone', 'HorizontalAlignment', 'center');
xlim([0 2.5*L]);  % 显示关键区域

% 图3：R的时空分布（仅[0,L]区域）
figure();
% 截取[0,L]区域的时空数据
R_region = R_SN(:, idx_SN_region1);
x_region = x_SN(idx_SN_region1);

[Xr, Tr] = meshgrid(x_region, time_SN);
surf(Xr, Tr, R_region, 'EdgeColor', 'none');
shading interp;
colorbar;
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('Time', 'FontSize', 12);
zlabel('R Concentration', 'FontSize', 12);
title('Spatiotemporal Dynamics of R', 'FontSize', 14);
view(2);
colormap jet;
xlim([0 L]);

% % 图4：R在最终时间步的空间分布（仅[0,L]区域）
% figure();
% plot(x_region, R_SD(end, idx_SD_region1), 'r', 'LineWidth', 2);
% xlabel('Position (x/L)', 'FontSize', 12);
% ylabel('R Concentration', 'FontSize', 12);
% title('Final Spatial Distribution of R', 'FontSize', 14);
% grid on;
% hold on;
% 
% % 标记关键位置
% plot(L, R_SD(end, idx_SD_region1(end)), 'ko', 'MarkerSize', 8, 'LineWidth', 2);
% text(L, 0.8*max(R_SD(end, :)), 'x = L', 'FontSize', 12);
% xlim([0 L]);
% ylim([0 max(R_region, [], 'all')]);
% 
% 
% figure();
% % 定义要绘制的行号和对应图例
% plot_rows = [97, 121, 145, 169, 193];
% legend_labels = {'0 hr', '12 hr', '24 hr', '36 hr', '48 hr'};
% 
% % 预先计算y轴范围（包含所有选定行）
% R_region = R_SD(plot_rows, idx_region1)+20.282;  % 提取所有选定行的数据
% max_R = max(R_region, [], 'all');         % 获取全局最大值
% 
% % 绘制所有选定行的曲线
% hold on;
% for i = 1:length(plot_rows)
%     plot(x(idx_region1), R_SD(plot_rows(i), idx_region1)+20.282, 'LineWidth', 2);
% end
% hold off;
% 
% % 添加标签和样式
% xlabel('Position (x/L)', 'FontSize', 12);
% ylabel('R Concentration', 'FontSize', 12);
% title('Spatial Distribution of R at Different Time Points', 'FontSize', 14); % 更新标题更准确
% grid on;
% legend(legend_labels, 'Location', 'best');  % 添加图例
% xlim([0 L]);
% ylim([20 max_R]);  % 使用计算出的最大值
% 
%%
figure();
% 定义要绘制的行号和对应图例
plot_rows = [97, 121, 145, 169, 193];
legend_labels = {'0 hr','0 hr', '12 hr', '12 hr', '24 hr', '24 hr', '36 hr', '36 hr', '48 hr', '48 hr'};

% 实验数据
SN_exp = ...
    [20.07687626	20.13150253	20.2195404	20.04707071	19.87367424	20.16420707	20.58806566	20.33053788	20.89411364
    24.08644949	24.3312298	24.22225253	23.73152273	23.40692677	23.53837879	23.70901263	23.22498232	24.0655404
    31.62083333	31.56509343	31.30369697	30.63824747	29.91150253	29.98888636	30.25240152	28.87346212	29.70011616
    38.3992197	38.69906061	37.97528535	37.17226263	35.93194192	36.19372727	36.18803535	34.16664141	34.77960859
    43.48065909	43.97180556	43.32663889	42.97163889	41.86369192	42.61744192	42.68552778	40.17673485	40.63083333];
x_exp = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9];

% 计算y轴范围（包含模拟数据和实验数据）
sim_data = R_SN(plot_rows, idx_SN_region1) + 20.282;
max_sim = max(sim_data, [], 'all');
max_exp = max(SN_exp, [], 'all');
max_R = max([max_sim, max_exp]);

% 绘制所有选定行的曲线和实验数据点
hold on;
% 获取默认颜色顺序
colors = get(gca, 'ColorOrder');

for i = 1:length(plot_rows)
    % 绘制模拟曲线
    plot(x_SN(idx_SN_region1), R_SN(plot_rows(i), idx_SN_region1) + 20.282, ...
        'Color', colors(i,:), 'LineWidth', 2);
    
    % 绘制实验数据点
    plot(x_exp, SN_exp(i, :), 'o', ...
        'MarkerEdgeColor', colors(i,:), ...
        'MarkerFaceColor', 'none', ...
        'LineWidth', 1.5, ...
        'MarkerSize', 8);
end
hold off;

% 添加标签和样式
xlabel('Position (x/L)', 'FontSize', 12);
ylabel('R Concentration', 'FontSize', 12);
title('Spatial Distribution: Simulation vs Experiment', 'FontSize', 14);
grid on;
legend(legend_labels, 'Location', 'best');
xlim([0 L]);
ylim([20 max_R]);  % 下限设为20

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
                R(i) = a* (term / (term + K^n)) + b + R_old(i)*(1-g);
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