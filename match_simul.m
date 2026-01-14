function sim_marker_matching_complete()
    clc; clear; close all;

    % --- 路径设置 ---
    % 请确保 efficient_pnp_gauss (EPnP_GN) 在路径下
    if exist('epnp', 'dir'), addpath epnp\; end
    addpath SRPnP;
    addpath OPnP;

    %% 1. 基础参数设置
    width = 2448; height = 2048;
    pixel_size_mm = 3.4e-3; f_mm = 35;
    
    % 相机内参
    fx = f_mm / pixel_size_mm; fy = fx;
    cx = width / 2; cy = height / 2;
    K = [fx, 0, cx; 0, fy, cy; 0, 0, 1];
    
    % 3D 坐标 (Ground Truth)
    pts3d_map = containers.Map('KeyType', 'int32', 'ValueType', 'any');
    data_3d = [
        1, -0.5977, 119.6644, 49.7042;
        2, -0.3116, 100.0031, 49.7346;
        3, -0.3347, 79.7212, 49.7342;
        4, 0.0000, 20.2677, 0.0000;
        5, 19.8696, 0.3551, 0.0035;
        6, 0.0000, 0.0000, 0.0000;
        7, -20.0916, 0.0927, 0.0075;
        8, 0.1774, -19.8517, 0.0021;
        9, 0.2526, -79.0333, 49.7844;
        10, 29.8784, -99.0601, 49.7825;
        11, 10.0528, -99.0347, 49.8143;
        12, -9.9231, -99.1172, 49.7992;
        13, -29.7733, -99.3615, 49.8123;
        14, 0.2882, -119.1413, 49.8173
    ];
    for i=1:size(data_3d,1)
        pts3d_map(data_3d(i,1)) = data_3d(i, 2:4);
    end

    %% 2. 仿真配置
    num_trials = 20000; % 仿真次数 (建议 2000~10000)
    noise_pixel_std = 0.5; % 像素噪声标准差
    
    % 数据记录容器
    log_dist = zeros(num_trials, 1);    % 距离
    log_angle = zeros(num_trials, 1);   % 角度
    log_success = false(num_trials, 1); % 是否匹配成功
    log_rpe = nan(num_trials, 1);       % 重投影误差
    log_valid = false(num_trials, 1);   % 是否在视野内
    
    fprintf('开始仿真 (Total: %d, Noise: %.1f px)...\n', num_trials, noise_pixel_std);
    
    %% 3. 循环仿真
    for i = 1:num_trials
        if mod(i, 500) == 0, fprintf('Progress: %d / %d\n', i, num_trials); end
        
        % --- A. 生成随机位姿 ---
        dist_z = 1500 + rand() * 2000; % 1.5m - 3.5m
        angle_deg = (rand() - 0.5) * 20; % -40 ~ 40度
        
        axis_rot = rand(1, 3) - 0.5; axis_rot = axis_rot / norm(axis_rot);
        R_gt = axang2rotm([axis_rot, deg2rad(angle_deg)]);
        offset_xy = (rand(1,2) - 0.5) * 200;
        T_gt = [offset_xy(1); offset_xy(2); dist_z];
        
        % 记录真值
        log_dist(i) = dist_z;
        log_angle(i) = abs(angle_deg);
        
        % --- B. 投影与加噪 ---
        pts_3d_array = data_3d(:, 2:4);
        % World -> Camera transform
        pts_cam = (R_gt * pts_3d_array')' + T_gt';
        pts_uv_clean = pts_cam * K';
        pts_uv_clean = pts_uv_clean ./ pts_uv_clean(:, 3);
        pts_uv = pts_uv_clean(:, 1:2);
        
        % 加噪
        pts_uv_noisy = pts_uv + randn(size(pts_uv)) * noise_pixel_std;
        
        % 检查视野
        in_view = all(pts_uv_noisy(:,1) >= 0 & pts_uv_noisy(:,1) <= width & ...
                      pts_uv_noisy(:,2) >= 0 & pts_uv_noisy(:,2) <= height);
        log_valid(i) = in_view;
        
        if ~in_view, continue; end
        
        % 构造输入 [u, v, real_id] (模拟只知道坐标，不知道ID)
        detected_pts = [pts_uv_noisy, (1:14)']; 
        
        % --- C. 执行算法 ---
        try
            [final_matches, ~] = run_pnp_matching_pipeline(detected_pts(:,1:2), pts3d_map, K);
        catch
            continue; 
        end
        
        % --- D. 验证与重计算误差 ---
        is_success = verify_match(final_matches, detected_pts);
        log_success(i) = is_success;
        
        if is_success
            % ====================================================
            % 核心修改：使用最终匹配的14个点，重新计算位姿 (PnP)
            % ====================================================
            
            % 1. 提取匹配好的 2D-3D 点对
            matched_img_pts = zeros(14, 2);
            matched_obj_pts = zeros(14, 3);
            
            for k = 1:14
                % final_matches(k) 返回的是 detected_pts 里的行索引
                idx_in_detected = final_matches(k);
                matched_img_pts(k, :) = detected_pts(idx_in_detected, 1:2); % 带噪观测值
                matched_obj_pts(k, :) = pts3d_map(k);                       % 真值3D坐标
            end
            
            % 2. 重新进行 PnP 解算 (求 R_new, T_new)
            [pose_new, ~] = evaluate_pnp_hypothesis(matched_obj_pts, matched_img_pts, K);
            
            if pose_new.valid
                % 3. 计算重投影误差
                P_cam_est = (pose_new.R * matched_obj_pts') + pose_new.T; % 3x14
                
                % 投影回像素平面
                uv_homo_est = K * P_cam_est;
                proj_uv_est = (uv_homo_est(1:2, :) ./ uv_homo_est(3, :))'; % 14x2
                
                % 计算与带噪观测点的 L2 距离
                diff = proj_uv_est - matched_img_pts;
                err_per_pt = sqrt(sum(diff.^2, 2));
                
                log_rpe(i) = mean(err_per_pt); % 记录平均误差
            else
                log_rpe(i) = NaN; % 极罕见：PnP数值解算失败
            end
        else
            log_rpe(i) = NaN; % 匹配失败，无误差数据
        end
    end

    %% 4. 数据整理与绘图
    % 过滤掉一开始就在视野外的数据
    valid_idx = log_valid == true;
    
    res.dist = log_dist(valid_idx);
    res.angle = log_angle(valid_idx);
    res.success = log_success(valid_idx);
    res.rpe = log_rpe(valid_idx);
    
    fprintf('\n========== 仿真结果 ==========\n');
    fprintf('有效测试次数: %d\n', sum(valid_idx));
    fprintf('匹配成功率: %.2f%%\n', (sum(res.success)/sum(valid_idx))*100);
    fprintf('平均重投影误差: %.4f pixel\n', mean(res.rpe(res.success), 'omitnan'));
    
    % 调用绘图函数
    plot_simulation_results(res);


    %% 5. 自动保存图片 (添加到主函数末尾)
    fprintf('正在保存图片...\n');
    
    % 保存图1：鲁棒性分析
    fig1 = findobj('Name', 'Robustness Analysis'); 
    if ~isempty(fig1)
        % 保存为高分辨率 PNG (300 DPI)
        exportgraphics(fig1, 'Fig1_Robustness.png', 'Resolution', 300);
        % 保存为矢量 PDF (适合 LaTeX)
        exportgraphics(fig1, 'Fig1_Robustness.pdf', 'ContentType', 'vector');

        savefig(fig1, 'Fig1_Robustness.fig');
    end
    
    % 保存图2：精度分析
    fig2 = findobj('Name', 'Accuracy Analysis');
    if ~isempty(fig2)
        exportgraphics(fig2, 'Fig2_Accuracy.png', 'Resolution', 300);
        exportgraphics(fig2, 'Fig2_Accuracy.pdf', 'ContentType', 'vector');
        savefig(fig2, 'Fig2_Accuracy.fig');
    end
    
    % 保存图3：空间分布
    fig3 = findobj('Name', 'Spatial Coverage');
    if ~isempty(fig3)
        exportgraphics(fig3, 'Fig3_Spatial.png', 'Resolution', 300);
        % 注意：散点图如果点太多，保存为矢量图会很卡，建议散点图只存高分PNG
        exportgraphics(fig3, 'Fig3_Spatial.pdf', 'ContentType', 'vector'); 
        savefig(fig3, 'Fig3_Spatial.fig');
    end
    
    fprintf('图片已保存至当前文件夹！\n');
end






%% ================= 绘图函数 (论文级图表) =================

function plot_simulation_results(res)
    set(0, 'DefaultAxesFontSize', 11);
    set(0, 'DefaultLineLineWidth', 1.5);
    
    %% 图1: 成功率分析 (鲁棒性)
    figure('Name', 'Robustness Analysis', 'Color', 'w', 'Position', [100, 200, 1000, 400]);
    
    % --- 子图1: 距离鲁棒性 ---
    subplot(1, 2, 1);
    edges_dist = linspace(1500, 3500, 11); 
    centers_dist = (edges_dist(1:end-1) + edges_dist(2:end)) / 2;
    acc_dist = zeros(1, 10);
    for k = 1:10
        idx = res.dist >= edges_dist(k) & res.dist < edges_dist(k+1);
        if sum(idx) > 0, acc_dist(k) = sum(res.success(idx)) / sum(idx) * 100; else, acc_dist(k) = NaN; end
    end
    plot(centers_dist/1000, acc_dist, '-o', 'Color', [0, 0.45, 0.74], 'MarkerFaceColor', 'b', 'LineWidth', 2);
    xlabel('Distance Z (m)'); ylabel('Success Rate (%)'); title('Success Rate vs. Distance');
    ylim([80, 101]); grid on;
    
    % --- 子图2: 视角鲁棒性 ---
    subplot(1, 2, 2);
    edges_ang = linspace(0, 40, 9);
    centers_ang = (edges_ang(1:end-1) + edges_ang(2:end)) / 2;
    acc_ang = zeros(1, 8);
    for k = 1:8
        idx = res.angle >= edges_ang(k) & res.angle < edges_ang(k+1);
        if sum(idx) > 0, acc_ang(k) = sum(res.success(idx)) / sum(idx) * 100; else, acc_ang(k) = NaN; end
    end
    plot(centers_ang, acc_ang, '-s', 'Color', [0.85, 0.33, 0.1], 'MarkerFaceColor', 'r', 'LineWidth', 2);
    xlabel('Viewing Angle (deg)'); ylabel('Success Rate (%)'); title('Success Rate vs. Angle');
    ylim([80, 101]); grid on;
    
    %% 图2: 精度分析 (重投影误差)
    figure('Name', 'Accuracy Analysis', 'Color', 'w', 'Position', [200, 200, 600, 400]);
    valid_rpe = res.rpe(res.success & ~isnan(res.rpe)); % 取成功且非NaN的数据
    
    histogram(valid_rpe, 50, 'Normalization', 'probability', 'FaceColor', [0.47, 0.67, 0.19], 'EdgeColor', 'w');
    grid on; xlabel('Reprojection Error (pixels)'); ylabel('Probability');
    title(['Error Distribution (Mean: ' num2str(mean(valid_rpe), '%.3f') ' px)']);
    
    % 嵌入 CDF 子图
    axes('Position',[.6 .55 .25 .25]); box on;
    sorted_err = sort(valid_rpe);
    y_cdf = (1:length(sorted_err)) / length(sorted_err);
    plot(sorted_err, y_cdf, 'k-', 'LineWidth', 2);
    grid on; title('CDF'); xlim([0, max(1, max(sorted_err))]);
    set(gca, 'FontSize', 8);

    %% 图3: 空间分布 (俯视图)
    figure('Name', 'Spatial Coverage', 'Color', 'w', 'Position', [300, 200, 500, 500]);
    
    % 为了绘图不卡顿，最多只画2000个点
    N_plot = min(2000, length(res.dist));
    idx_plot = randperm(length(res.dist), N_plot);
    
    d = res.dist(idx_plot);
    ang = res.angle(idx_plot);
    suc = res.success(idx_plot);
    
    % 极坐标生成示意图 (模拟俯视锥体)
    % 假设角度是随机向四周的，这里将其投影到 X-Z 平面
    % 用随机符号模拟左右分布
    signs = sign(rand(size(d)) - 0.5); 
    x_view = d .* sind(ang) .* signs;
    z_view = d .* cosd(ang);
    
    hold on;
    % 成功的点 (Green)
    scatter(x_view(suc), z_view(suc), 20, 'g', 'filled', 'MarkerFaceAlpha', 0.5);
    % 失败的点 (Red)
    if any(~suc)
        scatter(x_view(~suc), z_view(~suc), 50, 'r', 'filled', 'MarkerEdgeColor', 'k');
        legend('Successful Match', 'Failed Match', 'Location', 'SouthEast');
    else
        legend('Successful Match', 'Location', 'SouthEast');
    end
    
    axis equal; grid on;
    set(gca, 'YDir', 'reverse'); % Z轴向前
    xlabel('Lateral Offset (mm)'); ylabel('Depth Z (mm)');
    title('Test Sample Distribution (Top-Down)');
end

%% ================= 核心算法流程 (保持不变) =================

function [matched_ids, pose_est] = run_pnp_matching_pipeline(pts, pts3d_map, K)
    matched_ids = containers.Map('KeyType','int32','ValueType','int32');
    pose_est.R = eye(3); pose_est.T = [0;0;0];
    pose_est.found = false;
    
    N = size(pts, 1);
    if N ~= 14, return; end
    
    % Step 1: K-Means & 几何初筛
    opts = statset('Display','off');
    try
        [idx, ~] = kmeans(pts, 3, 'Replicates', 3, 'Options', opts);
    catch, return; end
    
    clusters = containers.Map('KeyType','int32','ValueType','any');
    for k=1:3, clusters(k) = find(idx==k); end
    
    lbl_a=-1; lbl_b=-1; lbl_c=-1;
    keys_c = keys(clusters);
    for k=1:length(keys_c)
        l = keys_c{k}; cnt = length(clusters(l));
        if cnt==3, lbl_a=l; elseif cnt==5, lbl_b=l; elseif cnt==6, lbl_c=l; end
    end
    if lbl_a==-1||lbl_b==-1||lbl_c==-1, return; end
    
    idx_a = clusters(lbl_a); idx_b = clusters(lbl_b); idx_c = clusters(lbl_c);
    pts_a = pts(idx_a, :); pts_b = pts(idx_b, :); pts_c = pts(idx_c, :);
    center_a = mean(pts_a, 1); center_b = mean(pts_b, 1); center_c = mean(pts_c, 1);
    
    % Cluster A (1,2,3)
    dists_ac = sum((pts_a - center_c).^2, 2);
    [~, s_a] = sort(dists_ac, 'descend');
    id1_idx = idx_a(s_a(1)); id2_idx = idx_a(s_a(2)); id3_idx = idx_a(s_a(3));
    
    % Cluster B (4,5,6,7,8)
    dists_ba = sum((pts_b - center_a).^2, 2); [~, i4_local] = min(dists_ba);
    dists_bc = sum((pts_b - center_c).^2, 2); [~, i8_local] = min(dists_bc);
    id4_idx = idx_b(i4_local); id8_idx = idx_b(i8_local);
    
    rem_b_local = setdiff(1:5, [i4_local, i8_local]);
    pts_mid = pts_b(rem_b_local, :); idx_mid = idx_b(rem_b_local);
    vec_4_8 = pts_b(i8_local,:) - pts_b(i4_local,:);
    cross_vals = zeros(3,1);
    for m=1:3
        v = pts_mid(m,:) - center_b;
        cross_vals(m) = vec_4_8(1)*v(2) - vec_4_8(2)*v(1);
    end
    [~, i6_mid_idx] = min(abs(cross_vals));
    id6_idx = idx_mid(i6_mid_idx);
    others_local = setdiff(1:3, i6_mid_idx);
    cand_idx_1 = idx_mid(others_local(1)); cand_idx_2 = idx_mid(others_local(2));
    
    % Cluster C (9, 14)
    dists_ca = sum((pts_c - center_a).^2, 2);
    [~, i9_local] = min(dists_ca); [~, i14_local] = max(dists_ca);
    id9_idx = idx_c(i9_local); id14_idx = idx_c(i14_local);
    
    % Step 2: 双假设验证
    base_ids = [1, 2, 3, 4, 6, 8, 9, 14];
    base_indices = [id1_idx, id2_idx, id3_idx, id4_idx, id6_idx, id8_idx, id9_idx, id14_idx];
    img_pts_base = pts(base_indices, :);
    obj_pts_base = zeros(8, 3);
    for k=1:8, obj_pts_base(k, :) = pts3d_map(base_ids(k)); end
    
    pt_cand1 = pts(cand_idx_1, :); pt_cand2 = pts(cand_idx_2, :);
    p3d_5 = pts3d_map(5); p3d_7 = pts3d_map(7);
    
    img_h1 = [img_pts_base; pt_cand1; pt_cand2]; obj_h1 = [obj_pts_base; p3d_5; p3d_7];
    [pose1, err1] = evaluate_pnp_hypothesis(obj_h1, img_h1, K);
    
    img_h2 = [img_pts_base; pt_cand1; pt_cand2]; obj_h2 = [obj_pts_base; p3d_7; p3d_5];
    [pose2, err2] = evaluate_pnp_hypothesis(obj_h2, img_h2, K);
    
    best_pose = [];
    if ~pose1.valid && ~pose2.valid, return;
    elseif pose1.valid && (~pose2.valid || err1 < err2), best_pose = pose1;
    else, best_pose = pose2; end
    
    pose_est.R = best_pose.R; pose_est.T = best_pose.T; pose_est.found = true;
    
    % Step 3: 全局匹配
    matched_ids_final = containers.Map('KeyType','int32','ValueType','int32');
    all_3d_pts = zeros(14, 3);
    for k=1:14, all_3d_pts(k, :) = pts3d_map(k); end
    
    P_cam = (best_pose.R * all_3d_pts') + best_pose.T;
    uv_homo = K * P_cam;
    projected_uv = (uv_homo(1:2, :) ./ uv_homo(3, :))';
    
    dist_4_8 = norm(projected_uv(4,:) - projected_uv(8,:));
    match_thresh = dist_4_8 / 3.0;
    
    for pid = 1:14
        uv_proj = projected_uv(pid, :);
        min_dist = 1e9; best_idx = -1;
        for j = 1:N
            d = norm(uv_proj - pts(j,:));
            if d < min_dist, min_dist = d; best_idx = j; end
        end
        if best_idx ~= -1 && min_dist < match_thresh
            matched_ids_final(pid) = int32(best_idx);
        end
    end
    matched_ids = matched_ids_final;
end

%% ================= PnP 工具函数 =================

function [res, error_val] = evaluate_pnp_hypothesis(obj_pts, img_pts, K)
    res.valid = false; res.R = eye(3); res.T = [0;0;0];
    error_val = 1e9;
    
    try
        N = size(img_pts, 1);
        img_homo = [img_pts, ones(N,1)]';
        norm_homo = K \ img_homo;
        img_norm = norm_homo(1:2, :)';
        
        % 尝试调用 EPnP_GN (如果用户有该文件)
        if exist('EPnP_GN', 'file')
             [R, t] = SRPnP1(obj_pts', img_norm');
        else
             % 如果没有 EPnP_GN，尝试用 Matlab 内置函数兜底 (需 Vision Toolbox)
             if exist('estimateWorldCameraPose', 'file')
                [rot, loc] = estimateWorldCameraPose(img_pts, obj_pts, cameraParameters('IntrinsicMatrix', K'), 'MaxReprojectionError', 100);
                R = rot'; t = loc' * rot';
             else
                error('Missing EPnP_GN or Vision Toolbox');
             end
        end
        
        P_cam = (R * obj_pts') + t;
        if any(P_cam(3,:) <= 0), return; end
        
        proj_homo = K * P_cam;
        proj_uv = (proj_homo(1:2, :) ./ proj_homo(3, :))';
        
        errors = sqrt(sum((proj_uv - img_pts).^2, 2));
        error_val = mean(errors);
        
        res.R = R; res.T = t; res.valid = true;
    catch
        res.valid = false;
    end
end

function success = verify_match(matched_ids, gt_data)
    success = true;
    if isempty(matched_ids) || length(matched_ids) < 14, success = false; return; end
    for id = 1:14
        if ~isKey(matched_ids, id), success = false; return; end
        idx = matched_ids(id);
        if gt_data(idx, 3) ~= id, success = false; return; end
    end
end


