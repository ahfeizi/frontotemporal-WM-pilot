function [armK, arm0, pairs] = sim_detect_rep(cfg, P, G, S)
% sim_detect_rep -- both designs for one repetition of one participant.
%
%   Design A: both arms use all good high-load trials (the saved design).
%   Design B: pooled high- and low-load trials in random order; the first nHigh
%             get kappa, the remaining nLow get kappa = 0. No trial is in both.
%
% armK  : nKappa x nDesign x nMeasure x nRef ROI means, set carrying kappa
% arm0  : nDesign x nMeasure x nRef ROI means, set carrying kappa = 0
% pairs : the same before averaging over pairs, for the direct check
nK = numel(cfg.kappas); nM = numel(cfg.measures); nR = numel(cfg.refs);
np = numel(G.fr) * numel(G.te);
armK = nan(nK, 2, nM, nR);  arm0 = nan(2, nM, nR);
pairs = struct('K', nan(np, nK, 2, nM, nR), 'O', nan(np, 2, nM, nR));

[setK, set0] = sim_detect_sets(P, S);
for r = 1:nR
    rf = cfg.refs{r};
    base = P.Z.(rf) + P.pF.(rf) .* S.s1;               % real data + source 1
    for d = 1:2
        ix = set0{d};
        v = local_conn(base(:,:,ix) + P.pT.(rf) .* S.n0(:,:,ix), G);
        pairs.O(:,d,:,r) = v;
        arm0(d,:,r) = mean(v, 1, 'omitnan');
    end
    for ik = 1:nK
        kap = cfg.kappas(ik);
        s2  = kap * S.s1d + sqrt(max(1-kap^2,0)) * S.nK;     % variance preserving
        for d = 1:2
            ix = setK{d};
            v = local_conn(base(:,:,ix) + P.pT.(rf) .* s2(:,:,ix), G);
            pairs.K(:,ik,d,:,r) = v;
            armK(ik,d,:,r) = mean(v, 1, 'omitnan');
        end
    end
end
end

function v = local_conn(seg, G)
    [plv, dwpli, imc] = util_conn_pairs(seg, G.fr, G.te);    % the battery's estimators
    v = [plv(:) dwpli(:) imc(:)];                            % order of cfg.measures
end
