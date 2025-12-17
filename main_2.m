clear; clc; close all;
addpath('C:\Users\69068\Desktop\R-3\code')
addpath('C:\Users\69068\Desktop\R-3\code\OIR')

% 假设数据加载
% data = load('CAD_1321_processed.mat'); 
data = load('H_46_processed.mat'); 

fs_raw = 300;

% --- 配置 ---
opts = struct();
opts.f_peak_band = [0.06 0.35];
opts.narrow_bw = 0.03;
opts.phase_bins = 24;
opts.detrend = true;
opts.bp = [0.03 0.8]; 
opts.welch_win_sec = 64;
opts.welch_olap = 0.5;
opts.nfft = 512;

% 四段：1 自由，2 0.2Hz，3 0.15Hz，4 0.1Hz
f0_list = [NaN, 0.20, 0.15, 0.10];
Phi = cell(4,1);
segdata = cell(4,1); % [新增] 用于存储仿真所需的输入数据

fprintf('--- Step 1: Feature Extraction ---\n');
for seg = 1:4
    ecg_seg  = data.refined_data(seg).ecg;
    resp_seg = data.refined_data(seg).resp;
    
    [rr4, resp4, t4] = signal_extraction(ecg_seg, resp_seg, fs_raw); 
    fs    = 4;
    rr4   = rr4(:);
    resp4 = resp4(:);
    
    if corr(resp4, rr4) > 0 
        resp4 = -resp4;
        fprintf('Seg %d: Detected inverted respiration, flipped.\n', seg);
    end
    
    % S-G -> Detrend -> Zscore -> Bandpass
    resp_in = resp4;
    med_val = median(resp_in);
    mad_val = median(abs(resp_in - med_val)); % 计算 MAD
    % 找出离群点并“削顶” (Clip)，而不是直接删掉(保持时间对齐)
    limit   = 4 * mad_val;              % 设定阈值 (通常 3-5 倍 MAD)
    resp_in(resp_in > med_val + limit) = med_val + limit;
    resp_in(resp_in < med_val - limit) = med_val - limit;
    % 平滑
    resp_in = sgolayfilt(resp_in, 3, 11);
    % 去趋势
    resp_in = detrend(resp_in);
    [b,a] = butter(2, opts.bp/(fs/2), 'bandpass');
    resp_in = filtfilt(b,a,resp_in);
    resp_in = zscore(resp_in); 
    
    % 存储用于后续仿真的数据
    segdata{seg}.resp    = resp_in; 
    segdata{seg}.fs      = fs;
    segdata{seg}.rr_mean = mean(rr4); % 用于模型基线校准
    segdata{seg}.f0      = f0_list(seg);
    
    % 特征计算
    opts.f0_override = f0_list(seg);
    args = namedargs2cell(opts);
    
    % 注意：这里传给 metrics 的 resp4 最好也是预处理过的，保持一致性
    M = crc_segment_metrics(rr4, resp4, fs, args{:});
    
    Phi{seg} = struct();
    Phi{seg}.f0    = M.freq.f0;
    Phi{seg}.Habs  = M.freq.gain_f0;
    Phi{seg}.Hang  = M.freq.phase_f0;
    Phi{seg}.tau   = M.freq.delay_f0;
    Phi{seg}.coh2  = M.freq.coh_f0;
    Phi{seg}.RPR   = M.freq.RPR;
    Phi{seg}.loop  = [M.loop.RSA_amp, M.loop.loop_area, M.loop.a_major, M.loop.theta];
    
    fprintf('Seg=%d, f0=%.2f, |H|=%.3f, tau=%.3f, coh=%.2f\n',...
        seg, Phi{seg}.f0, Phi{seg}.Habs, Phi{seg}.tau, Phi{seg}.coh2);
end

%% --- Step 2: Inverse Modeling (ABC Rejection) ---
fprintf('\n--- Step 2: Starting ABC Inversion ---\n');

% 1. 定义先验范围 (Priors) - 根据你的生理认知调整
pri = struct();
pri.G_RSA    = [0.0, 0.6];   % RSA增益 (s/a.u.)
% pri.G_RSA    = [0.0, 0.3];
pri.tau_RSA  = [0.1, 4.0];   % 迷走延迟 (s)
pri.tau_d    = [0.0, 2.0];   % 纯呼吸延迟 (s)
pri.sat_s    = [0.5, 5.0];   % 饱和度 (a.u.)
pri.G_slow   = [0.0, 0.3];   % 慢波增益
pri.tau_slow = [5.0, 50.0];  % 慢波时间常数
pri.a        = [0.9, 1.1];   % 校准缩放 default [0.5 1.5]
pri.b        = [-0.2, 0.2];  % 校准偏置 (s)
pri.sigma    = [0.0, 0.02];   % 噪声强度
pri.rho      = [-0.5, 0.9];  % 噪声色度

% 2. 定义特征权重 (w_features)
% 顺序对应: [Habs, tau, coh2, RPR, loop(4个)]
% 建议重点关注 Habs 和 tau
w_feat = [200.0;  ... % Habs (增益) - 最重要 defualt 2
          2.0;  ... % tau (延迟) - 最重要
          0.5;  ... % coh2
          0.5;  ... % RPR
          1.0; 0.5; 0.5; 0.5]; % Loop metrics

% 3. 运行 ABC
Nsamp = 20000;  % 采样次数 (正式跑建议 50000+)
Kkeep = 50;    % 保留前 K 个最优解

% 调用改进后的 ABC 函数 (支持相干性加权)
post = abc_rejection_subject(segdata, Phi, opts, pri, w_feat, Nsamp, Kkeep);

% 4. 结果展示
fprintf('\n--- Inversion Results (Top %d samples) ---\n', Kkeep);
param_names = {'G_RSA', 'tau_RSA', 'tau_d', 'sat_s', 'G_slow', 'tau_slow', 'a', 'b', 'sig', 'rho'};
mu = mean(post.samples, 1);
sd = std(post.samples, 0, 1);

for k = 1:10
    fprintf('%-10s: %.4f +/- %.4f\n', param_names{k}, mu(k), sd(k));
end

% 可视化 G_RSA vs tau_RSA (诊断核心)
figure; 
scatter(post.samples(:,2), post.samples(:,1), 40, post.dist, 'filled');
xlabel('\tau_{RSA} (s)'); ylabel('G_{RSA} (s/a.u.)');
title('Posterior Manifold: Mechanism Parameters');
colorbar; colormap(jet); grid on;