function [P, G] = sim_detect_prep(cfg, manifest, subj, G)
% sim_detect_prep -- one participant's real data, ready for injection.
%
% The real ROI rows (average reference and CSD) are band-passed and Hilbert
% transformed ONCE on the continuous recording and cut into the maintenance
% windows of all good trials, high and low load. Because every step is linear,
% an injected data set is these windows plus the injected signals' windows.
%
% G : forward model, CSD operator and ROI indices; pass [] the first time.
% P : .Z.average/.Z.csd (nroi x wlen x ntr, complex), .isHigh, .run, .start,
%     .n (samples per run), .pF/.pT (injection patterns per reference),
%     .sF/.sT, .obs_roi_sd, .ok (false if a load has < cfg.min_trials trials)

keys = manifest.key(manifest.subject == string(subj));
win  = round(cfg.maint_window * cfg.srate);
wlen = win(2) - win(1) + 1;
P = struct('subj', char(subj), 'wlen', wlen, 'isHigh', logical([]), 'run', [], ...
           'start', [], 'n', zeros(1,numel(keys)), 'ok', false);

TR = cell(1, numel(keys));
for k = 1:numel(keys)
    T = load(fullfile(cfg.deriv_dir, [char(keys(k)) '_trials.mat']));
    if isempty(T.trials), continue; end
    sel = T.trials([T.trials.good]);
    if isempty(sel), continue; end
    TR{k} = sel;
    P.isHigh = [P.isHigh strcmp({sel.load}, 'high')];
    P.run    = [P.run repmat(k, 1, numel(sel))];
    P.start  = [P.start [sel.lock_sample] + win(1)];
end
P.ntr = numel(P.isHigh);
if sum(P.isHigh) < cfg.min_trials || sum(~P.isHigh) < cfg.min_trials, return; end

band = cfg.bands.(cfg.target_band);
nroi = numel(cfg.roi_frontal) + numel(cfg.roi_temporal);
P.Z.average = complex(zeros(nroi, wlen, P.ntr));
P.Z.csd     = complex(zeros(nroi, wlen, P.ntr));
sds = [];
for k = 1:numel(keys)
    [~, EEG] = evalc('pop_loadset(''filename'',[char(keys(k)) ''_clean.set''],''filepath'',cfg.deriv_dir)');
    if EEG.srate ~= cfg.srate, error('%s: sampling rate %g.', keys(k), EEG.srate); end
    if isempty(G), G = local_geometry(cfg, EEG); end
    if ~isequal(reshape({EEG.chanlocs.labels},1,[]), G.labels)
        error('%s: montage differs from the forward model.', keys(k));
    end
    X = double(EEG.data); clear EEG
    X = X - mean(X, 1);                                % average reference
    P.n(k) = size(X, 2);
    Xb  = util_bandpass(X(G.iroi,:), cfg.srate, band, cfg.filt_order_factor);
    sds = [sds std(Xb, 0, 2)']; %#ok<AGROW>
    Zc  = struct('average', hilbert(Xb.').', 'csd', []);
    Xb  = util_bandpass(G.Crow * X, cfg.srate, band, cfg.filt_order_factor);
    Zc.csd = hilbert(Xb.').';
    clear X Xb
    for t = find(P.run == k)
        a = P.start(t); z = a + wlen - 1;
        if a < 1 || z > P.n(k), error('%s: trial window outside the recording.', keys(k)); end
        P.Z.average(:,:,t) = Zc.average(:, a:z);
        P.Z.csd(:,:,t)     = Zc.csd(:, a:z);
    end
end

% injection scale and sensor patterns, exactly as sim_inject_power.m
P.obs_roi_sd = mean(sds);
P.sF = cfg.inject_frac * P.obs_roi_sd / mean(abs(G.gF(G.iroi)));
P.sT = cfg.inject_frac * P.obs_roi_sd / mean(abs(G.gT(G.iroi)));
gFa = G.gF - mean(G.gF);  gTa = G.gT - mean(G.gT);
P.pF.average = P.sF * gFa(G.iroi);   P.pT.average = P.sT * gTa(G.iroi);
P.pF.csd     = P.sF * (G.Crow*gFa);  P.pT.csd     = P.sT * (G.Crow*gTa);
P.ok = true;
end

% ======================= local functions =======================
function G = local_geometry(cfg, EEG)
    % Uses copies of the saved forward model and CSD operator, so that the
    % originals in revision/sim/cache can never be rewritten from here.
    if ~isfolder(cfg.cache_dir), mkdir(cfg.cache_dir); end
    for f = {'sim_inject_forward_ds004117.mat', 'sim_csd_operator_ds004117.mat'}
        dst = fullfile(cfg.cache_dir, f{1});
        if ~isfile(dst), copyfile(fullfile(cfg.old_cache_dir, f{1}), dst); end
    end
    ft_raw = eeglab2fieldtrip(EEG, 'raw', 'none');
    G = struct();
    F = sim_inject_forward(cfg, ft_raw.elec, ft_raw.label, 'ds004117');
    [C, csd_labels] = sim_util_csd(cfg, F.elec, F.labels, cfg.srate, 'ds004117');
    roi = [cfg.roi_frontal cfg.roi_temporal];
    G.labels = F.labels;
    G.iroi   = local_idx(F.labels, roi);
    G.Crow   = C(local_idx(csd_labels, roi), :);
    G.gF     = F.sites.frontal.gain;
    G.gT     = F.sites.temporal.gain;
    G.fr     = 1:numel(cfg.roi_frontal);
    G.te     = numel(cfg.roi_frontal) + (1:numel(cfg.roi_temporal));
end

function idx = local_idx(have, want)
    [tf, idx] = ismember(upper(want), upper(reshape(cellstr(have), 1, [])));
    if ~all(tf), error('channel %s not found.', strjoin(want(~tf), ', ')); end
end
