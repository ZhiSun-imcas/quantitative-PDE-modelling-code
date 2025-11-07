%% 计算ERD50相对于未扰动的相对变化
% 确定未扰动参数的索引（扰动因子为1，即第11个因子）
base_idx = 11;

% 初始化存储相对变化值的结构体
relative_change_SD = struct();
relative_change_SN = struct();

% 遍历所有参数
for p_idx = 1:num_params
    param_name = params{p_idx};
    
    % 获取未扰动基准值
    base_SD = ERD50_SD.(param_name)(base_idx);
    base_SN = ERD50_SN.(param_name)(base_idx);
    
    % 初始化相对变化数组
    rel_chg_SD = nan(size(ERD50_SD.(param_name)));
    rel_chg_SN = nan(size(ERD50_SN.(param_name)));
    
    % 计算每个扰动因子下的相对变化
    for f_idx = 1:21
        % 只处理有效值（非NaN）
        if ~isnan(ERD50_SD.(param_name)(f_idx)) && ~isnan(base_SD)
            rel_chg_SD(f_idx) = (ERD50_SD.(param_name)(f_idx) - base_SD) / base_SD;
        end
        
        if ~isnan(ERD50_SN.(param_name)(f_idx)) && ~isnan(base_SN)
            rel_chg_SN(f_idx) = (ERD50_SN.(param_name)(f_idx) - base_SN) / base_SN;
        end
    end
    
    % 存储结果
    relative_change_SD.(param_name) = rel_chg_SD;
    relative_change_SN.(param_name) = rel_chg_SN;
end

%%
% 保存相对变化结果
save('relative_changes.mat', 'relative_change_SD', 'relative_change_SN', 'perturb_factors');