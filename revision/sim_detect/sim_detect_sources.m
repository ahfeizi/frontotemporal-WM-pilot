function [S, raw] = sim_detect_sources(cfg, P, seed)
% sim_detect_sources -- the source signals of one repetition.
%
% Draw order is that of sim_inject_power.m (per run: source 1, source-2 noise of
% the kappa = 0 arm, source-2 noise of the kappa arm), so a saved seed gives the
% saved signals. The split for Design B is drawn afterwards and disturbs nothing.
%
% S.s1, S.n0, S.nK, S.s1d : 1 x wlen x ntr analytic signals in the trial windows
% S.perm                  : random order of the pooled trials (Design B)
% raw (optional)          : the continuous signals per run, for the direct check
band = cfg.bands.(cfg.target_band);
tau  = (cfg.phase_offset_deg/360) * cfg.srate / mean(band);       % samples
rng(seed, 'twister');
W = complex(zeros(4, P.wlen, P.ntr));
raw = cell(1, numel(P.n));
for k = 1:numel(P.n)
    n  = P.n(k);
    s1 = local_bandnoise(n, cfg.srate, band, cfg.filt_order_factor);
    n0 = local_bandnoise(n, cfg.srate, band, cfg.filt_order_factor);
    nK = local_bandnoise(n, cfg.srate, band, cfg.filt_order_factor);
    X  = [s1; n0; nK; local_delay(s1, tau)];
    if nargout > 1, raw{k} = X; end
    Z  = hilbert(util_bandpass(X, cfg.srate, band, cfg.filt_order_factor).').';
    for t = find(P.run == k)
        W(:,:,t) = Z(:, P.start(t) + (0:P.wlen-1));
    end
end
S = struct('s1', W(1,:,:), 'n0', W(2,:,:), 'nK', W(3,:,:), 's1d', W(4,:,:), ...
           'perm', randperm(P.ntr));
end

% ======================= copied from sim_inject_power.m =======================
function s = local_bandnoise(n, srate, band, order_factor)
    s = util_bandpass(randn(1,n), srate, band, order_factor);
    sd = std(s);
    if sd > 0, s = s / sd; end
end

function y = local_delay(x, tau)
    if tau == 0, y = x; return; end
    n = numel(x);
    X = fft(x);
    k = 0:n-1;
    f = k; f(k > n/2) = k(k > n/2) - n;
    y = real(ifft(X .* exp(-2i*pi*f*tau/n)));
    s = std(y); if s > 0, y = y / s; end
end
