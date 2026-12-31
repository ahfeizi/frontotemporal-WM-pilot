function sim_detect_stage1(mode)
% sim_detect_stage1 -- detectable-coupling pilot, Stage 1 (ds004117, N = 22).
%
%   sim_detect_stage1('check')   self-tests, comparison with direct computation,
%                                kappa versus coherence, and the run time.
%                                Never starts the full run.
%   sim_detect_stage1('run')     the full run. Resumable: run it again after an
%                                interruption. Needs a passed check.
% Then: sim_detect_stage1_report
%
% Writes only to revision/sim_detect/results and revision/sim_detect/cache.
if nargin < 1, error('Say sim_detect_stage1(''check'') or sim_detect_stage1(''run'').'); end
cfg = sim_detect_config();
if ~isfolder(cfg.s1_dir), mkdir(cfg.s1_dir); end
sim_util_path(cfg, {'ft_defaults','ft_prepare_leadfield','ft_prepare_sourcemodel', ...
                    'ft_scalpcurrentdensity','ft_convert_units','ft_datatype_sens'});
M = load(fullfile(cfg.deriv_dir, 'manifest.mat')); manifest = M.manifest;
subjects = unique(string(manifest.subject), 'stable');
switch mode
    case 'check', local_check(cfg, manifest, subjects);
    case 'run',   local_run(cfg, manifest, subjects);
    otherwise,    error('unknown mode "%s".', mode);
end
end

% ======================= full run =======================
function local_run(cfg, manifest, subjects)
    f = fullfile(cfg.out_dir, 'stage1_check.md');
    if ~isfile(f) || ~contains(fileread(f), 'ALL CHECKS PASSED')
        error('Run sim_detect_stage1(''check'') first; %s does not say ALL CHECKS PASSED.', f);
    end
    G = []; tAll = tic; nNew = 0;
    for su = 1:numel(subjects)                      % su sets the seed, as in the saved run
        subj = char(subjects(su));
        fm = fullfile(cfg.s1_dir, [subj '.mat']);
        R = local_load(cfg, fm);
        if ~isempty(R) && all(R.done), fprintf('%s complete, skipping\n', subj); continue; end
        [P, G] = sim_detect_prep(cfg, manifest, subj, G);
        if ~P.ok, fprintf('%s: too few good trials, not analysed\n', subj); continue; end
        if isempty(R), R = local_empty(cfg, P, su); end
        if ~isequal(R.n_samples, P.n) || R.n_high ~= sum(P.isHigh) || abs(R.obs_roi_sd/P.obs_roi_sd - 1) > 1e-9
            error('%s was started on different data. Move that file away to start it again.', fm);
        end
        t0 = tic; n0 = sum(R.done);
        for rep = find(~R.done)
            S = sim_detect_sources(cfg, P, R.seed(rep));
            [armK, arm0] = sim_detect_rep(cfg, P, G, S);
            R.armK(rep,:,:,:,:) = armK;
            R.arm0(rep,:,:,:)   = arm0;
            R.done(rep) = true; nNew = nNew + 1;
            if mod(rep, cfg.save_every) == 0 || rep == cfg.n_rep
                local_save(fm, R);
                fprintf('  %s %d/%d repetitions (%.1f s each)\n', subj, sum(R.done), cfg.n_rep, ...
                    toc(t0)/(sum(R.done)-n0));
            end
        end
        fprintf('%s complete (%d of %d participants in the list; %.2f h so far)\n', ...
            subj, su, numel(subjects), toc(tAll)/3600);
    end
    fprintf('\nDone: %d new repetitions in %.2f h. Now run sim_detect_stage1_report\n', nNew, toc(tAll)/3600);
end

function R = local_empty(cfg, P, su)
    nK = numel(cfg.kappas); nM = numel(cfg.measures); nR = numel(cfg.refs);
    R = struct('subj', P.subj, 'su', su, 'seed', cfg.seed_base + 1e6*su + 1e3*(1:cfg.n_rep), ...
        'done', false(1, cfg.n_rep), 'kappas', cfg.kappas, 'inject_frac', cfg.inject_frac, ...
        'phase_offset_deg', cfg.phase_offset_deg, 'n_high', sum(P.isHigh), 'n_low', sum(~P.isHigh), ...
        'n_samples', P.n, 'obs_roi_sd', P.obs_roi_sd, 'sF', P.sF, 'sT', P.sT);
    R.armK = nan(cfg.n_rep, nK, 2, nM, nR);
    R.arm0 = nan(cfg.n_rep, 2, nM, nR);
end

function R = local_load(cfg, fm)
    R = [];
    if ~isfile(fm), return; end
    L = load(fm, 'R'); R = L.R;
    if ~isequal(R.kappas, cfg.kappas) || numel(R.done) ~= cfg.n_rep || ...
            R.inject_frac ~= cfg.inject_frac || R.phase_offset_deg ~= cfg.phase_offset_deg
        error('%s was made with other settings. Move it away to start again.', fm);
    end
end

function local_save(fm, R)
    % complete file first, then swap, so an interruption cannot leave half a file
    tmp = [fm(1:end-4) '_writing.mat'];
    save(tmp, 'R');
    [ok, msg] = movefile(tmp, fm, 'f');
    if ~ok, error('could not write %s: %s', fm, msg); end
end

% ======================= checks and run time =======================
function local_check(cfg, manifest, subjects)
    L = {'# Stage 1 checks (sim_detect_stage1.m, mode check)', ...
         sprintf('Run %s on %s.', datestr(now, 'yyyy-mm-dd HH:MM'), subjects(1))}; %#ok<TNOW1,DATST>
    ok = true(0);

    % 1. small functions against known answers
    [p, dz] = sim_detect_ttest([1 2 3 4 5]');                      % t = 4.2426, df 4
    e1 = abs(p - 0.013235) < 1e-5 && abs(dz - 1.8973666) < 1e-6;
    k  = sim_detect_kappa80([0 .2 .6 1; 0 .1 .2 .3; 0 .8 .5 1], [0 .1 .2 .3], .8);
    e2 = max(abs(k([1 3]) - [.25; .1])) < 1e-12 && isinf(k(2));
    sim_detect_stage1_report('selftest');                          % errors if it breaks
    ok(end+1) = e1 && e2;
    L{end+1} = sprintf('- t test, kappa80 and report self-test: %s', local_pf(ok(end)));

    % 2. fast path against sim_inject_battery on fully built continuous data
    [P, G] = sim_detect_prep(cfg, manifest, subjects(1), []);
    if ~P.ok, error('the first participant has too few trials.'); end
    seed = cfg.seed_base + 1e6*1 + 1e3*1;
    [S, raw] = sim_detect_sources(cfg, P, seed);
    [~, ~, pr] = sim_detect_rep(cfg, P, G, S);
    kc = find(ismember(cfg.kappas, [0 0.3 0.7]));
    err = local_direct(cfg, manifest, P, G, S, raw, pr, kc);
    ok(end+1) = err < 1e-9;
    L{end+1} = sprintf(['- fast path versus direct computation (both designs, both references, ' ...
        '3 measures, kappa 0/0.3/0.7): largest relative error %.2e, limit 1e-9: %s'], err, local_pf(ok(end)));

    % 3. injection scale against the saved run (information only)
    T = readtable(fullfile(cfg.old_out_dir,'sim_inject_contrasts.csv'), 'TextType','string');
    q = find(T.subject == subjects(1), 1);
    L{end+1} = sprintf('- frontal injection scale: saved run %.6g, rebuilt data %.6g (ratio %.5f)', ...
        T.inject_scale_frontal(q), P.sF, P.sF / T.inject_scale_frontal(q));
    clear T

    % 4. kappa versus within-band magnitude coherence, on long signals
    Q = struct('n', 3e6, 'run', [], 'start', [], 'ntr', 0, 'wlen', P.wlen);
    [~, raw] = sim_detect_sources(cfg, Q, 20261230);
    kk = [0.1 0.2 0.3 0.5]; coh = zeros(size(kk));
    for i = 1:numel(kk)
        s2 = kk(i)*raw{1}(4,:) + sqrt(1-kk(i)^2)*raw{1}(3,:);
        [c2, f] = mscohere(raw{1}(1,:), s2, hann(1000), 500, 1000, cfg.srate);
        b = f >= 4 & f <= 7;
        coh(i) = mean(sqrt(c2(b)));
    end
    ok(end+1) = max(abs(coh - kk)) < 0.02;
    L{end+1} = sprintf('- kappa %s gives mean 4-7 Hz magnitude coherence %s (limit 0.02 apart): %s', ...
        mat2str(kk), mat2str(coh, 4), local_pf(ok(end)));

    % 5. run time, one participant x one repetition, after one warm-up
    t = zeros(1,3);
    for i = 1:3
        t0 = tic;
        S = sim_detect_sources(cfg, P, seed + i);
        sim_detect_rep(cfg, P, G, S);
        t(i) = toc(t0);
    end
    s1 = mean(t(2:3)); nS = 22;
    L{end+1} = sprintf('- one participant x one repetition: %.2f s', s1);
    L{end+1} = sprintf('- projected full run: %.1f h (%d participants x %d repetitions)', ...
        s1*nS*cfg.n_rep/3600, nS, cfg.n_rep);
    if all(ok), L{end+1} = '**ALL CHECKS PASSED**'; else, L{end+1} = '**FAILED: do not start the run**'; end

    f = fullfile(cfg.out_dir, 'stage1_check.md');
    fid = fopen(f, 'w'); fprintf(fid, '%s\n', L{:}); fclose(fid);
    fprintf('\n%s\n', L{:});
    fprintf('\nwritten to %s\nThe full run was NOT started.\n', f);
end

function err = local_direct(cfg, manifest, P, G, S, raw, pr, kc)
    % The saved code's way: build the continuous ROI data of every arm and hand
    % it to sim_inject_battery.m, which filters, transforms, cuts and pools.
    keys = manifest.key(manifest.subject == string(P.subj));
    win = round(cfg.maint_window * cfg.srate);
    X = cell(1, numel(keys));
    for k = 1:numel(keys)
        [~, EEG] = evalc('pop_loadset(''filename'',[char(keys(k)) ''_clean.set''],''filepath'',cfg.deriv_dir)');
        D = double(EEG.data); D = D - mean(D, 1);
        X{k} = struct('average', D(G.iroi,:), 'csd', G.Crow * D);
    end
    [setK, set0] = sim_detect_sets(P, S);
    err = 0;
    for d = 1:2
        for ik = [0 kc]                             % 0 = the arm without coupling
            if ik == 0, ix = set0{d}; else, ix = setK{d}; end
            arm = struct('srate',{},'locks',{},'average',{},'csd',{});
            for k = 1:numel(keys)
                r = raw{k};
                if ik == 0
                    s2 = r(2,:);
                else
                    kap = cfg.kappas(ik); s2 = kap*r(4,:) + sqrt(1-kap^2)*r(3,:);
                end
                arm(k).srate = cfg.srate;
                arm(k).locks = P.start(ix(P.run(ix) == k)) - win(1);
                for rf = cfg.refs
                    arm(k).(rf{1}) = X{k}.(rf{1}) + P.pF.(rf{1})*r(1,:) + P.pT.(rf{1})*s2;
                end
            end
            V = sim_inject_battery(cfg, arm, win, P.wlen, G.fr, G.te, false);
            if V.ntrials_used ~= numel(ix), error('direct path used %d trials, expected %d.', V.ntrials_used, numel(ix)); end
            for r = 1:numel(cfg.refs)
                for m = 1:numel(cfg.measures)
                    ref = V.(cfg.refs{r}).hilbert.(cfg.target_band).(cfg.measures{m})(:);
                    if ik == 0, got = pr.O(:,d,m,r); else, got = pr.K(:,ik,d,m,r); end
                    err = max(err, max(abs(got - ref)) / max(abs(ref)));
                end
            end
        end
    end
end

function s = local_pf(tf)
    if tf, s = 'PASS'; else, s = 'FAIL'; end
end
