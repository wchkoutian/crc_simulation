function rr_sim = simulate_rr_minimal(resp, fs, theta, rr_mean)
% resp: Nx1 (4Hz), rr_mean: 用观测段均值做 baseline（减少不可辨识）
% theta = [G_RSA, tau_RSA, tau_d, sat_s, G_slow, tau_slow, a, b, sigma, rho]

G_RSA  = theta(1);
tauF   = theta(2);
tau_d  = theta(3);
sat_s  = theta(4);
G_slow = theta(5);
tauS   = theta(6);
a      = theta(7);
b      = theta(8);
sig    = theta(9);
rho    = theta(10);

dt = 1/fs;
N  = length(resp);
t  = (0:N-1)'/fs;

% 1) fractional delay on resp
resp_d = interp1(t, resp, t - tau_d, 'pchip', 'extrap');

% 2) saturation (dimensionless)
u = tanh(resp_d / max(sat_s,1e-6));

% 3) fast/slow first-order filters
xF = zeros(N,1);
xS = zeros(N,1);
for k=1:N-1
    xF(k+1) = xF(k) + dt*(u(k) - xF(k))/max(tauF,1e-3);
    xS(k+1) = xS(k) + dt*(u(k) - xS(k))/max(tauS,1e-3);
end

% 4) colored residual delta (AR1)
delta = zeros(N,1);
epsn = randn(N,1);
for k=2:N
    delta(k) = rho*delta(k-1) + sig*epsn(k);
end

% 5) compose RR (baseline from obs mean)
x_total = G_RSA * xF + G_slow * xS;
rr_sim = rr_mean + a * x_total + b + delta;
% rr_sim = rr_mean + a*(G_RSA*xF + G_slow*xS) + b + delta;
end
