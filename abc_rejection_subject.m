function post = abc_rejection_subject(segdata, Phi_obs, opts, pri, w, Nsamp, Kkeep)
% segdata{2,3,4}: struct with fields resp, fs, rr_mean, f0
% pri: prior ranges for theta
% post.samples: Kkeep x 10 posterior samples

theta_all = zeros(Nsamp,10);
dist_all  = inf(Nsamp,1);

for i = 1:Nsamp
    % 1. 采样参数
    theta = sample_theta_prior(pri);
    
    if theta(2)<=0 || theta(6)<=0 || theta(4)<=0, continue; end

    % 2. 跨段计算总距离
    dsum = 0;
    total_segment_weight = 0; % 用于归一化 (可选)

    % 只针对 Paced Breathing 段 (2, 3, 4) 进行反演
    for seg = [2 3 4] 
        % --- [关键修改 A] 获取该段的观测相干性 ---
        coh_obs = Phi_obs{seg}.coh2;
        
        % --- [关键修改 B] 定义段权重 w_k ---
        % 策略 1 (硬门控)：如果相干性 < 0.5，权重直接为 0 (完全不看这一段)
        if coh_obs < 0.5
            w_seg = 0;
        else
            % 策略 2 (软加权)：相干性越高，权重越大 (平方让好数据更重要)
            w_seg = coh_obs^2; 
        end
        
        % 如果这一段被剔除了 (w_seg=0)，就跳过仿真，节省时间
        if w_seg == 0
            continue; 
        end

        % --- 正常仿真 ---
        Phi_sim = Phi_sim_from_theta(segdata{seg}.resp, segdata{seg}.fs, ...
            theta, segdata{seg}.rr_mean, opts, segdata{seg}.f0);
        
        % 计算这一段的特征距离 (传入内部特征权重 w)
        dist_seg = phi_distance(Phi_sim, Phi_obs{seg}, w);
        
        % --- [关键修改 C] 加权累加 ---
        dsum = dsum + w_seg * dist_seg;
        total_segment_weight = total_segment_weight + w_seg;
    end
    
    % 防止所有段都被剔除导致 dsum=0 (那是极差的情况，不是极好)
    if total_segment_weight == 0
        dsum = Inf; 
    end

    theta_all(i,:) = theta;
    dist_all(i)    = dsum;
end

% 取最小的 Kkeep
[~,ord] = sort(dist_all,'ascend');
valid_idx = isfinite(dist_all(ord));
ord = ord(valid_idx);

num_keep = min(Kkeep, length(ord));
post.samples = theta_all(ord(1:num_keep), :);
post.dist    = dist_all(ord(1:num_keep));
end

function theta = sample_theta_prior(pri)
% pri.* 给出上下界；你按数据量级调
theta = zeros(1,10);
theta(1)  = randu(pri.G_RSA);      % G_RSA
theta(2)  = randu(pri.tau_RSA);    % tau_RSA
theta(3)  = randu(pri.tau_d);      % delay
theta(4)  = randu(pri.sat_s);      % saturation scale
theta(5)  = randu(pri.G_slow);     % G_slow
theta(6)  = randu(pri.tau_slow);   % tau_slow
theta(7)  = randu(pri.a);          % a
theta(8)  = randu(pri.b);          % b
theta(9)  = randu(pri.sigma);      % sigma
theta(10) = randu(pri.rho);        % rho
end

function x = randu(rng2)
x = rng2(1) + (rng2(2)-rng2(1))*rand;
end
