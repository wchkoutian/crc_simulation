function M = crc_freq_response_metrics(resp, rr, fs, opts)

Lw = max(16, round(opts.welch_win_sec*fs));
Lw = min(Lw, length(resp));
win = hann(Lw);
nover = round(opts.welch_olap * Lw);
nfft = opts.nfft;

[Pxx,f] = pwelch(resp, win, nover, nfft, fs);
[Pyy,~] = pwelch(rr,   win, nover, nfft, fs);
[Pxy,~] = cpsd(rr, resp, win, nover, nfft, fs);  % YX

H   = Pxy ./ (Pxx + eps);
Coh = (abs(Pxy).^2) ./ (Pxx .* Pyy + eps);

if ~isnan(opts.f0_override)
    f0 = opts.f0_override;
else
    band = (f >= opts.f_peak_band(1)) & (f <= opts.f_peak_band(2));
    [~,ii] = max(Pxx(band));
    f0 = f(find(band,1,'first') + ii - 1);
end
[~,k0] = min(abs(f - f0));

gain0  = abs(H(k0));
phase0 = angle(H(k0));

% delay0 = -phase0/(2*pi*f(k0));
df_idx = 2;
f_local = f(k0-df_idx : k0+df_idx);
phi_local = unwrap(angle(H(k0-df_idx : k0+df_idx)));
p = polyfit(f_local, phi_local, 1);
dPhi_df = p(1);
delay0 = -1 / (2*pi) * dPhi_df;

coh0   = Coh(k0);

bw = opts.narrow_bw;
inband  = (f >= (f0-bw)) & (f <= (f0+bw));
outband = (f >= opts.f_peak_band(1)) & (f <= opts.f_peak_band(2)) & ~inband;

P_rr_in  = trapz(f(inband),  Pyy(inband));
P_rr_out = trapz(f(outband), Pyy(outband));
RPR = P_rr_in / (P_rr_in + P_rr_out + eps);

M = struct();
M.f=f; M.Pxx=Pxx; M.Pyy=Pyy; M.Pxy=Pxy;
M.H=H; M.coh=Coh;

M.f0=f0;
M.gain_f0=gain0;
M.phase_f0=phase0;
M.delay_f0=delay0;
M.coh_f0=coh0;
M.RPR=RPR;
end
