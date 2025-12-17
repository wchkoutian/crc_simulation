function M = crc_phase_loop_metrics(resp, rr, fs, opts)

phi = angle(hilbert(resp));
phi = unwrap(phi);
phi = mod(phi, 2*pi);

Nb = opts.phase_bins;
edges = linspace(0,2*pi,Nb+1);
rr_bin = nan(Nb,1);
resp_bin = nan(Nb,1);

for b=1:Nb
    idx = (phi>=edges(b)) & (phi<edges(b+1));
    if nnz(idx) >= max(3, round(0.5*fs))
        rr_bin(b)   = mean(rr(idx));
        resp_bin(b) = mean(resp(idx));
    end
end

RSA_amp = max(rr_bin) - min(rr_bin);

X = [resp, rr];
X = X - mean(X,1);
C = cov(X,1);
[V,D] = eig(C);
[evals,ord] = sort(diag(D),'descend');
V = V(:,ord);
major_vec = V(:,1);
theta = atan2(major_vec(2), major_vec(1));
a_major = 2*sqrt(max(evals(1),0));

valid = ~isnan(resp_bin) & ~isnan(rr_bin);
xb = resp_bin(valid); yb = rr_bin(valid);
xb=[xb;xb(1)]; yb=[yb;yb(1)];
loop_area = 0.5*abs(sum(xb(1:end-1).*yb(2:end) - xb(2:end).*yb(1:end-1)));

M=struct();
M.RSA_amp=RSA_amp;
M.loop_area=loop_area;
M.a_major=a_major;
M.theta=theta;
M.rr_phase=rr_bin;
M.resp_phase=resp_bin;
end
