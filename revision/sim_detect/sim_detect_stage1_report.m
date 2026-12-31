function sim_detect_stage1_report(mode)
% sim_detect_stage1_report -- detection rates, kappa80 and the Stage 1 questions.
%
%   sim_detect_stage1_report             needs the complete Stage 1 run
%   sim_detect_stage1_report('selftest') made-up data in a temporary folder
%
% Detection: two-sided paired t test over participants, p < cfg.alpha.
% kappa80: linear interpolation on the seven planned kappas (0.25 is left out).
% Intervals: percentile bootstrap over whole repetitions, the same resampled
% repetitions for every kappa, design, measure and reference.
%
% REPRODUCTION RULE (fixed before the run). Repetitions 1-100 of Design A have
% the seeds of the saved curve. For kappa 0, 0.25 and 0.5 and every measure x
% reference, the 95% Newcombe interval for (new rate - saved rate) must contain
% 0. All 18 must hold; otherwise Stage 1 stops there. Repetitions 101-200 have
% new seeds and are reported beside it without deciding.
%
% Writes to revision/sim_detect/results: stage1_cells.csv, stage1_curve.csv,
% stage1_kappa80.csv, stage1_reproduction.csv, stage1_inference_check.csv,
% stage1_seeds.csv, STAGE1_REPORT.md
if nargin < 1, mode = 'full'; end
cfg = sim_detect_config();
if strcmp(mode, 'selftest')
    d = tempname; mkdir(d);
    cleaner = onCleanup(@() rmdir(d, 's'));
    cfg.out_dir = d; cfg.s1_dir = fullfile(d, 'stage1'); mkdir(cfg.s1_dir);
    cfg.n_boot = 50; cfg.n_infer_check = 4;
    local_fake(cfg);
    evalc('local_report(cfg)');
    if ~isfile(fullfile(d, 'STAGE1_REPORT.md')), error('report self-test wrote nothing.'); end
    clear cleaner
    return
end
local_report(cfg);
end

function local_report(cfg)
nK = numel(cfg.kappas); nM = numel(cfg.measures); nR = numel(cfg.refs); nD = 2;

% ---------------- load ----------------
F = dir(fullfile(cfg.s1_dir, 'sub-*.mat'));
F = F(~contains({F.name}, '_writing'));
nS = numel(F);
C = nan(nS, cfg.n_rep, nK, nD, nM, nR);
fid = fopen(fullfile(cfg.out_dir, 'stage1_seeds.csv'), 'w');
fprintf(fid, 'subject,n_high,n_low,first_seed,last_seed,seed_step\n');
for s = 1:nS
    L = load(fullfile(F(s).folder, F(s).name)); R = L.R;
    if ~all(R.done), error('%s is not finished. Run sim_detect_stage1(''run'') again.', F(s).name); end
    if ~isequal(R.kappas, cfg.kappas), error('%s has other kappas.', F(s).name); end
    C(s,:,:,:,:,:) = R.armK - reshape(R.arm0, [cfg.n_rep 1 nD nM nR]);
    fprintf(fid, '%s,%d,%d,%d,%d,%d\n', R.subj, R.n_high, R.n_low, R.seed(1), R.seed(end), R.seed(2)-R.seed(1));
end
fclose(fid);
if nS ~= 22, error('%d participants found, 22 expected.', nS); end

sz = [cfg.n_rep nK nD nM nR];
[p, dz] = sim_detect_ttest(reshape(C, nS, []));
P = reshape(p, sz); DZ = reshape(dz, sz);
D = P < cfg.alpha;                                       % detected or not

% ---------------- every cell ----------------
[ir, ik, id, im, ig] = ndgrid(1:cfg.n_rep, 1:nK, 1:nD, 1:nM, 1:nR);
T = table(reshape(string(cfg.designs(id(:))),[],1), reshape(string(cfg.refs(ig(:))),[],1), ...
    reshape(string(cfg.measures(im(:))),[],1), reshape(cfg.kappas(ik(:)),[],1), ir(:), DZ(:), P(:), double(D(:)), ...
    'VariableNames', {'design','reference','measure','kappa','rep','dz','p_t','detected'});
writetable(T, fullfile(cfg.out_dir, 'stage1_cells.csv'));

% ---------------- curve ----------------
rate = reshape(mean(D, 1), [nK nD nM nR]);
fid = fopen(fullfile(cfg.out_dir, 'stage1_curve.csv'), 'w');
fprintf(fid, 'design,reference,measure,kappa,n_rep,n_subjects,p_detect,wilson_lo,wilson_hi,dz_mean\n');
for d = 1:nD, for g = 1:nR, for m = 1:nM, for k = 1:nK %#ok<ALIGN>
    [lo, hi] = local_wilson(sum(D(:,k,d,m,g)), cfg.n_rep);
    fprintf(fid, '%s,%s,%s,%g,%d,%d,%.6f,%.6f,%.6f,%.17g\n', cfg.designs{d}, cfg.refs{g}, cfg.measures{m}, ...
        cfg.kappas(k), cfg.n_rep, nS, rate(k,d,m,g), lo, hi, mean(DZ(:,k,d,m,g)));
end, end, end, end
fclose(fid);

% ---------------- 1. does Design A reproduce the saved curve ----------------
old = readtable(fullfile(cfg.old_out_dir, 'sim_inject_curve.csv'), 'TextType','string');
cel = readtable(fullfile(cfg.old_out_dir, 'sim_inject_percell.csv'), 'TextType','string');
cel = cel(cel.band == cfg.target_band & cel.decomposition == "hilbert", :);
i1 = 1:cfg.n_rep_old; i2 = cfg.n_rep_old+1:cfg.n_rep; nOK = 0; nOK2 = 0; nCmp = 0;
fid = fopen(fullfile(cfg.out_dir, 'stage1_reproduction.csv'), 'w');
fprintf(fid, ['reference,measure,kappa,saved_rate,new_rate_same_seeds,diff,diff_lo,diff_hi,contains_0,' ...
    'reps_decided_differently,dz_correlation,new_rate_new_seeds,diff2_lo,diff2_hi,contains_0_new_seeds\n']);
for g = 1:nR, for m = 1:nM, for kap = cfg.kappas_rep %#ok<ALIGN>
    k = find(cfg.kappas == kap);
    q = old.band == cfg.target_band & old.decomposition == "hilbert" & old.reference == cfg.refs{g} & ...
        old.measure == cfg.measures{m} & abs(old.kappa - kap) < 1e-12;
    c = sortrows(cel(cel.reference == cfg.refs{g} & cel.measure == cfg.measures{m} & abs(cel.kappa - kap) < 1e-12, :), 'rep');
    if sum(q) ~= 1 || ~isequal(c.rep(:)', i1), error('saved results incomplete for %s %s %g.', cfg.refs{g}, cfg.measures{m}, kap); end
    x0 = round(old.p_detect(q) * cfg.n_rep_old);
    x1 = sum(D(i1,k,1,m,g)); x2 = sum(D(i2,k,1,m,g));
    [lo, hi]   = local_newcombe(x1, numel(i1), x0, cfg.n_rep_old);
    [lo2, hi2] = local_newcombe(x2, numel(i2), x0, cfg.n_rep_old);
    in1 = lo <= 0 && hi >= 0; in2 = lo2 <= 0 && hi2 >= 0;
    nCmp = nCmp + 1; nOK = nOK + in1; nOK2 = nOK2 + in2;
    r = corrcoef(c.dz, DZ(i1,k,1,m,g));
    fprintf(fid, '%s,%s,%g,%.4f,%.4f,%+.4f,%.4f,%.4f,%d,%d,%.6f,%.4f,%.4f,%.4f,%d\n', cfg.refs{g}, cfg.measures{m}, kap, ...
        x0/cfg.n_rep_old, x1/numel(i1), x1/numel(i1) - x0/cfg.n_rep_old, lo, hi, in1, ...
        sum((c.p < cfg.alpha) ~= D(i1,k,1,m,g)), r(1,2), x2/numel(i2), lo2, hi2, in2);
end, end, end
fclose(fid);
reproduced = nOK == nCmp;

% ---------------- 2. kappa80 with bootstrap over repetitions ----------------
[~, k7] = ismember(cfg.kappas_k80, cfg.kappas);
rng(cfg.boot_seed, 'twister');
B = randi(cfg.n_rep, cfg.n_rep, cfg.n_boot);
K = nan(nD, nM, nR); Kb = nan(cfg.n_boot, nD, nM, nR);
for d = 1:nD, for m = 1:nM, for g = 1:nR %#ok<ALIGN>
    Q  = double(D(:,k7,d,m,g));
    K(d,m,g) = sim_detect_kappa80(mean(Q,1), cfg.kappas_k80, cfg.target_detect);
    rb = zeros(cfg.n_boot, numel(k7));
    for k = 1:numel(k7), v = Q(:,k); rb(:,k) = mean(v(B), 1)'; end
    Kb(:,d,m,g) = sim_detect_kappa80(rb, cfg.kappas_k80, cfg.target_detect);
end, end, end
fid = fopen(fullfile(cfg.out_dir, 'stage1_kappa80.csv'), 'w');
fprintf(fid, 'design,reference,measure,kappa80,lo95,hi95,boot_share_not_reached,fp_rate,fp_lo,fp_hi,max_rate\n');
Lk = {};
for d = 1:nD, for g = 1:nR %#ok<ALIGN>
    txt = '';
    for m = 1:nM
        b = sort(Kb(:,d,m,g));
        lo = b(max(1,ceil(.025*cfg.n_boot))); hi = b(ceil(.975*cfg.n_boot));
        x = sum(D(:,cfg.kappas==0,d,m,g)); [fl, fh] = local_wilson(x, cfg.n_rep);
        fprintf(fid, '%s,%s,%s,%s,%s,%s,%.4f,%.4f,%.4f,%.4f,%.4f\n', cfg.designs{d}, cfg.refs{g}, cfg.measures{m}, ...
            local_k(K(d,m,g)), local_k(lo), local_k(hi), mean(isinf(b)), x/cfg.n_rep, fl, fh, max(rate(k7,d,m,g)));
        txt = [txt sprintf('%s %s [%s, %s], FP %.1f%%; ', cfg.measures{m}, local_k(K(d,m,g)), ...
            local_k(lo), local_k(hi), 100*x/cfg.n_rep)]; %#ok<AGROW>
    end
    Lk{end+1} = sprintf('- %s, %s: %s', cfg.designs{d}, cfg.refs{g}, txt); %#ok<AGROW>
end, end
fclose(fid);

% ---------------- 3. ranking of the measures ----------------
Lr = {};
for g = 1:nR
    same = squeeze(all(local_rank(Kb(:,1,:,g)) == local_rank(Kb(:,2,:,g)), 2));
    ra = local_rank(K(1,:,g)); rb = local_rank(K(2,:,g));
    if isequal(ra, rb), w = 'unchanged'; else, w = 'CHANGED'; end
    Lr{end+1} = sprintf('- ranking, %s: %s (A: %s; B: %s); same in A and B in %.0f%% of bootstrap samples', cfg.refs{g}, w, ...
        local_order(cfg, K(1,:,g)), local_order(cfg, K(2,:,g)), 100*mean(same)); %#ok<AGROW>
end

% ---------------- 4. t test against the existing inference module ----------------
rng(cfg.boot_seed + 1, 'twister');
pick = sort(randperm(numel(P), cfg.n_infer_check));
X = reshape(C, nS, [])';
keys = arrayfun(@(i) sprintf('cell%d', i), pick, 'UniformOutput', false);
E = sim_util_stats(cfg, keys, X(pick,:), 'stage1');
dt = P(pick(:)) < cfg.alpha; dm = E.p_perm(:) < cfg.alpha;
J = [T(pick,:), table(E.p(:), E.p_perm(:), dt(:) == dm, 'VariableNames', {'p_t_module','p_signflip','same_decision'})];
writetable(J, fullfile(cfg.out_dir, 'stage1_inference_check.csv'));

% ---------------- summary ----------------
a = find(strcmp(cfg.measures,'dwPLI')); 
L = {'# Stage 1 report (sim_detect_stage1_report.m)', ...
    sprintf('F3-T7, %g deg, %.2g x ROI amplitude, N = %d, %d repetitions, Hilbert, theta.', ...
        cfg.phase_offset_deg, cfg.inject_frac, nS, cfg.n_rep)};
if reproduced, w = 'REPRODUCED'; else, w = 'NOT REPRODUCED: stop and explain before anything else'; end
L{end+1} = sprintf('- saved curve: **%s** (same seeds %d of %d; new seeds %d of %d, information only)', w, nOK, nCmp, nOK2, nCmp);
L = [L Lk Lr];
r = K(2,a,1) / K(1,a,1); b = sort(Kb(:,2,a,1) ./ Kb(:,1,a,1)); b(isnan(b)) = [];
if isempty(b), b = NaN; end
L{end+1} = sprintf('- dwPLI, average reference: kappa80 in B / kappa80 in A = %.3f [%.3f, %.3f]', r, ...
    b(max(1,ceil(.025*numel(b)))), b(ceil(.975*numel(b))));
L{end+1} = sprintf('- t test and existing module agree in %d of %d random cells; largest t-test p difference %.1e', ...
    sum(J.same_decision), height(J), max(abs(J.p_t - J.p_t_module)));
L{end+1} = 'Files: stage1_curve.csv, stage1_kappa80.csv, stage1_reproduction.csv, stage1_inference_check.csv, stage1_cells.csv';
fid = fopen(fullfile(cfg.out_dir, 'STAGE1_REPORT.md'), 'w'); fprintf(fid, '%s\n', L{:}); fclose(fid);
fprintf('%s\n', L{:});
end

% ======================= local functions =======================
function [lo, hi] = local_wilson(x, n)
    z = 1.959963984540054; p = x/n;
    c = (p + z^2/(2*n)) / (1 + z^2/n);
    h = z/(1 + z^2/n) * sqrt(p*(1-p)/n + z^2/(4*n^2));
    lo = max(0, c - h); hi = min(1, c + h);
end

function [lo, hi] = local_newcombe(x1, n1, x2, n2)
    p1 = x1/n1; p2 = x2/n2;
    [l1, u1] = local_wilson(x1, n1); [l2, u2] = local_wilson(x2, n2);
    lo = p1 - p2 - sqrt((p1-l1)^2 + (u2-p2)^2);
    hi = p1 - p2 + sqrt((u1-p1)^2 + (p2-l2)^2);
end

function s = local_k(v)
    if isinf(v), s = 'not reached'; else, s = sprintf('%.4f', v); end
end

function r = local_rank(k)
    % rank of each measure per row (1 = lowest kappa80); ties share a rank
    k = reshape(k, size(k,1), []);
    if size(k,2) == 1, k = k'; end
    r = zeros(size(k));
    for j = 1:size(k,2), r(:,j) = 1 + sum(k < k(:,j), 2); end
end

function s = local_order(cfg, k)
    k = k(:)'; [~, o] = sort(k); s = strjoin(cfg.measures(o), ' < ');
    if any(isinf(k)), s = [s ' (not reached: ' strjoin(cfg.measures(isinf(k)), ', ') ')']; end
end

function local_fake(cfg)
    % 22 made-up participants whose contrast grows with kappa
    rng(1, 'twister'); nK = numel(cfg.kappas); nM = numel(cfg.measures); nR = numel(cfg.refs);
    for s = 1:22
        R = struct('subj', sprintf('sub-%03d', s), 'n_high', 30, 'n_low', 31, 'kappas', cfg.kappas, ...
            'done', true(1,cfg.n_rep), 'seed', 1000*(1:cfg.n_rep));
        R.arm0 = randn(cfg.n_rep, 2, nM, nR);
        R.armK = randn(cfg.n_rep, nK, 2, nM, nR) + 3*reshape(cfg.kappas, 1, []);
        save(fullfile(cfg.s1_dir, sprintf('sub-%03d.mat', s)), 'R');
    end
end
