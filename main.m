clear; clc; close all;
addpath('C:\Users\69068\Desktop\R-3\code')
addpath('C:\Users\69068\Desktop\R-3\code\OIR')

data = load('CAD_1321_processed.mat');   % 或 CAD_1321_processed.mat
fs_raw = 300;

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

for seg = 1:4
    ecg_seg  = data.refined_data(seg).ecg;
    resp_seg = data.refined_data(seg).resp;

    [rr4, resp4, t4] = signal_extraction(ecg_seg, resp_seg, fs_raw); 
    % 关键假设：signal_extraction 输出的是“均匀采样”序列，且 fs=4 Hz
    fs = 4;
    rr4   = rr4(:);
    resp4 = resp4(:);
    
    if corr(resp4, rr4) > 0 
        resp = -resp;
        fprintf('Detected inverted respiration, flipped.\n');
    end

    opts.f0_override = f0_list(seg);   % paced 段强制 f0；自由呼吸让它自动找峰
    
    %     M = crc_segment_metrics(rr4, resp4, fs, opts);
    args = namedargs2cell(opts);
    M = crc_segment_metrics(rr4, resp4, fs, args{:});
    
    % 取你关心的 Φ
    Phi{seg} = struct();
    Phi{seg}.f0    = M.freq.f0;
    Phi{seg}.Habs  = M.freq.gain_f0;
    Phi{seg}.Hang  = M.freq.phase_f0;
    Phi{seg}.tau   = M.freq.delay_f0;
    Phi{seg}.coh2  = M.freq.coh_f0;
    Phi{seg}.RPR   = M.freq.RPR;
    Phi{seg}.loop  = [M.loop.RSA_amp, M.loop.loop_area, M.loop.a_major, M.loop.theta];

    fprintf('seg=%d, f0=%.3f, |H|=%.4g, tau=%.3f, coh=%.3f, RPR=%.3f\n',...
        seg, Phi{seg}.f0, Phi{seg}.Habs, Phi{seg}.tau, Phi{seg}.coh2, Phi{seg}.RPR);
end
