function d = phi_distance(Phi_sim, Phi_obs, w)
% w: 权重向量，例如 w=[1 1 1 2 1 0.5 0.2 ...] 自己调
% 处理相位要 wrap
z_sim = [Phi_sim.Habs; Phi_sim.tau; Phi_sim.coh2; Phi_sim.RPR; Phi_sim.loop(:)];
z_obs = [Phi_obs.Habs; Phi_obs.tau; Phi_obs.coh2; Phi_obs.RPR; Phi_obs.loop(:)];

% 相位差单独处理（wrap 到 [-pi,pi]），可选加入
dphi = angle(exp(1j*(Phi_sim.Hang - Phi_obs.Hang)));

% 组装
z_sim2 = [z_sim; dphi];
z_obs2 = [z_obs; 0];

w = w(:);

if length(w) ~= length(z_sim2)
    w = ones(size(z_sim2));
end

d = sum(w .* (z_sim2 - z_obs2).^2);
end
