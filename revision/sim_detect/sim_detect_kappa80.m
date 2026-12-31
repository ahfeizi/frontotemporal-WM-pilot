function k80 = sim_detect_kappa80(rate, kappas, target)
% sim_detect_kappa80 -- coupling at which detection first reaches the target.
%   rate : m x nKappa detection rates. Linear interpolation between the first
%   level at or above the target and the level before it. Inf = not reached.
k80 = inf(size(rate,1), 1);
for i = 1:size(rate,1)
    j = find(rate(i,:) >= target, 1);
    if isempty(j), continue; end
    if j == 1, k80(i) = kappas(1); continue; end
    k80(i) = kappas(j-1) + (target - rate(i,j-1)) / (rate(i,j) - rate(i,j-1)) * (kappas(j) - kappas(j-1));
end
end
