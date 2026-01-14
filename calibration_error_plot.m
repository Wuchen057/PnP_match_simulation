% ---------------------------------------------------------
% 假设你的标定结果变量名为 cameraParams
% ---------------------------------------------------------
if ~exist('cameraParams', 'var')
    error('工作区中未找到 cameraParams 变量，请先加载！');
end

% 1. 计算误差
errors = cameraParams.ReprojectionErrors;
magnitudes = sqrt(errors(:,1,:).^2 + errors(:,2,:).^2);
meanErrorPerImage = squeeze(mean(magnitudes, 1));

% 2. 绘制条形图
figure('Name', '每幅图像的重投影误差', 'Color', 'w');
b = bar(meanErrorPerImage);

% --- 修改颜色部分 ---
% [R, G, B] 值范围 0-1
% 这里使用淡蓝色 (类似于 SkyBlue)
b.FaceColor = [0.53, 0.81, 0.98]; 
b.EdgeColor = 'none'; % 去掉边框线，让颜色看起来更柔和

% --- 美化图表 ---
xlabel('图像索引 (Image Index)', 'FontSize', 12);
ylabel('平均重投影误差 (像素)', 'FontSize', 12);
title(['标定图像的平均重投影误差分布 (均值: 0.0758', ' pixels)'], 'FontSize', 12);
grid on;
axis tight;

% 3. 绘制总体平均线 (深蓝色虚线，形成对比)
hold on;
globalMean = mean(meanErrorPerImage);
yline(globalMean, '--', 'Color', [0, 0.45, 0.74], 'LineWidth', 2, 'Label', '总体平均误差');

