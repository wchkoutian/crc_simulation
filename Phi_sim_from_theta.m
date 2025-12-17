function Phi = Phi_sim_from_theta(resp, fs, theta, rr_mean, opts, f0_override)
rr_sim = simulate_rr_minimal(resp, fs, theta, rr_mean);

opts.f0_override = f0_override;
args = namedargs2cell(opts);
M = crc_segment_metrics(rr_sim, resp, fs, args{:});
% M = crc_segment_metrics(rr_sim, resp, fs, opts);

Phi = struct();
Phi.Habs = M.freq.gain_f0;
Phi.Hang = M.freq.phase_f0;
Phi.tau  = M.freq.delay_f0;
Phi.coh2 = M.freq.coh_f0;
Phi.RPR  = M.freq.RPR;
Phi.loop = [M.loop.RSA_amp, M.loop.loop_area, M.loop.a_major, M.loop.theta];
end
