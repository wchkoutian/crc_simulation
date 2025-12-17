function M = crc_segment_metrics(rr, resp, fs, opts)
% rr, resp: Nx1 (均匀采样), fs=4 Hz
    arguments
        rr (:,1) double
        resp (:,1) double
        fs (1,1) double = 4
        
        % --- 下面是“名称-值”参数定义 ---
        % MATLAB 会自动检测 'detrend', true 这样的输入，
        % 并把它们打包成 opts.detrend
        
        opts.detrend (1,1) logical = true
        opts.bp (1,2) double = [0.03 0.8]
        opts.welch_win_sec (1,1) double = 64
        opts.welch_olap (1,1) double = 0.5
        opts.nfft (1,1) double = 512
        opts.f_peak_band (1,2) double = [0.06 0.35]
        opts.f0_override double = NaN
        opts.narrow_bw (1,1) double = 0.03
        opts.phase_bins (1,1) double = 24
    end

    x = resp(:); y = rr(:);

    med_val = median(x);
    mad_val = median(abs(x - med_val)); % 计算 MAD
    % 找出离群点并“削顶” (Clip)，而不是直接删掉(保持时间对齐)
    limit   = 4 * mad_val;              % 设定阈值 (通常 3-5 倍 MAD)
    x(x > med_val + limit) = med_val + limit;
    x(x < med_val - limit) = med_val - limit;

    x = sgolayfilt(x, 3, 11);

    if opts.detrend
        x = detrend(x);
        y = detrend(y);
    end
    
    [b,a] = butter(2, opts.bp/(fs/2), 'bandpass');
    x = filtfilt(b,a,x);
    y = filtfilt(b,a,y);

    x = zscore(x);
    
    M.freq = crc_freq_response_metrics(x, y, fs, opts);
    M.loop = crc_phase_loop_metrics(x, y, fs, opts);
end
