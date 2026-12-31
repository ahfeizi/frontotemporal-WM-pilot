function [setK, set0] = sim_detect_sets(P, S)
% sim_detect_sets -- trial indices of the kappa and the kappa = 0 set, per design.
nH = sum(P.isHigh);
setK = {find(P.isHigh), S.perm(1:nH)};
set0 = {find(P.isHigh), S.perm(nH+1:end)};
if ~isempty(intersect(setK{2}, set0{2})) || numel(set0{2}) ~= sum(~P.isHigh)
    error('Design B split is wrong.');
end
end
