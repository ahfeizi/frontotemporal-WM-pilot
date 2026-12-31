function [p, dz, t] = sim_detect_ttest(X)
% sim_detect_ttest -- two-sided paired t test on contrasts, along dimension 1.
n  = size(X, 1);
if any(~isfinite(X(:))), error('non-finite contrast.'); end
dz = mean(X, 1) ./ std(X, 0, 1);
t  = dz * sqrt(n);
p  = betainc((n-1) ./ ((n-1) + t.^2), (n-1)/2, 0.5);
end
