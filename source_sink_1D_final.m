clear; clc;

%%
% 参数设置
L = 1.0;          % 参考长度
D = 0.1;          % 扩散系数
V = 1.0;          % x=0处生成速率
W = 2.0;          % 降解速率常数
T_final = 30;     % 模拟总时间
dx = 0.01;        % 空间步长
dt = 0.00005;      % 时间步长，满足稳定性条件 dt <= dx^2/(2*D)

% 计算网格
x = 0:dx:10*L;     % 空间网格 (0 到 10L)
N = length(x);     % 网格点数
nt = round(T_final / dt); % 时间步数

% 区域划分索引
idx_region1 = find(x <= L);                % [0, L]: 纯扩散
idx_region2 = find(x > L & x <= .25+L);   % (L, 1.25L]: 扩散+降解
idx_region3 = find(x > .25+L);            % (1.25L, 10L]: 纯扩散

% 初始条件: P(x,0) = 0
P = zeros(1, N);

% 用于存储解的矩阵（用于绘制时空图）
save_interval = 50;  % 保存解的间隔步数
num_saves = floor(nt / save_interval);
P_save = zeros(num_saves+1, N);
time_save = zeros(num_saves+1, 1);
save_count = 1;
P_save(save_count, :) = P;
time_save(save_count) = 0;

% 显式时间积分循环
for k = 1:nt
    P_old = P; % 保存前一时间步的解
    
    % 内部点更新 (使用扩散项的中心差分)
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
    % x=0: Neumann边界 (-D dP/dx = V)
    P(1) = P(2) + (V * dx) / D;
    % x=2L: Neumann边界 (dP/dx = 0)
    P(N) = P(N-1);
    
    % 保存当前时间步的结果
    if mod(k, save_interval) == 0
        save_count = save_count + 1;
        P_save(save_count, :) = P;
        time_save(save_count) = k * dt;
    end
end

%% 结果可视化
% 空间分布（最终时间步）
figure;
plot(x, P, 'b', 'LineWidth', 1.5);
xlabel('Field Position / L');
ylabel('Morphogen Concentration');
title('Morphogen Spatial Distribution');
grid on;
hold on;

% 标记区域边界
line([L, L], [0, max(P)], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
line([1.25*L, 1.25*L], [0, max(P)], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1);
text(0.5*L, 0.9*max(P), 'Developmental Field', 'HorizontalAlignment', 'center');
text(1.125*L, 0.8*max(P), 'Null Zone', 'HorizontalAlignment', 'center');
% text(1.625*L, 0.9*max(P), '', 'HorizontalAlignment', 'center');

% 时空分布图
figure;
set(gcf, "unit", "centimeters", "position", [0 0 20 40]);
set(gca, "position", [0.25 0.25 0.5 0.5]);
set(gca, 'FontSize', 12)
[X, T] = meshgrid(x, time_save);
surf(X, T, P_save, 'EdgeColor', 'none');
shading interp;
colorbar;
xlim([0 1]);
xlabel('Field Position / L', "FontSize", 16);
ylabel('Time', "FontSize", 16);
gca.FontSize = 12;
view(2);