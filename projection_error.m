clc; clear; close all;

%% 1. 数据输入
% 请将下面的数值替换为您实际采集的14个点位的重投影误差
% 这里生成了一些随机数据作为演示
errors = [0.280008, 0.270007, 0.264258, 0.233814, 0.252476, 0.288539, 0.268646, ...
          0.26, 0.27, 0.28, 0.26, 0.27, 0.24, 0.23];

% 检查数据个数
n_points = length(errors);
x_axis = 1:n_points;

%% 2. 计算统计量
mean_val = mean(errors);   % 计算均值
std_val = std(errors);     % 计算标准差

%% 3. 绘图
figure('Color', 'w'); % 设置背景为白色
hold on; box on; grid on;

% 绘制柱状图（表示每个点的误差）
b = bar(x_axis, errors);
b.FaceColor = [0.68, 0.85, 0.9]; % 浅蓝色填充
b.EdgeColor = 'none';

% 绘制折线图（连接各个点，观察趋势）
p = plot(x_axis, errors, '-o', ...
    'LineWidth', 1.5, ...
    'MarkerSize', 6, ...
    'MarkerEdgeColor', [0, 0.45, 0.74], ...
    'MarkerFaceColor', 'w', ...
    'Color', [0, 0.45, 0.74]);

% 绘制均值线（虚线表示）
yline(mean_val, '--r', 'LineWidth', 2, 'Label', '均值');

%% 4. 图表修饰
title('所有点位重投影误差统计', 'FontSize', 14, 'FontWeight', 'bold');
xlabel('点位序号 (Point ID)', 'FontSize', 12);
ylabel('重投影误差 (pixels)', 'FontSize', 12);
xlim([0.5, n_points + 0.5]); % 设置X轴范围
set(gca, 'XTick', 1:n_points); % 确保每个点都有刻度

%% 5. 在图角标注统计信息
% 准备显示的文本
info_str = {['均值 (Mean): ' num2str(mean_val, '%.4f') ' px'], ...
            ['标准差 (Std): ' num2str(std_val, '%.4f') ' px']};

% 创建文本框 (位置参数 [x y w h] 归一化坐标，左下角为0,0)
% 这里设置在左上角
annotation('textbox', [0.8, 0.8, 0.2, 0.1], ...
           'String', info_str, ...
           'FontSize', 11, ...
           'BackgroundColor', 'white', ...
           'EdgeColor', 'black', ...
           'FitBoxToText', 'on');

hold off;