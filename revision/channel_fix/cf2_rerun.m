function cf2_rerun()
% cf2_rerun.m -- Dataset 2 sensitivity analyses repeated on the correct channels.
%
% WHY. A_trial_equalisation.m, H_wavelet_cycles.m and I_estimator_crosscheck.m
% (revision/) chose their channels with  have(cellfun(@(l) any(strcmpi(have,l)), roi)).
% The logical mask runs over the ROI list but indexes the montage, so it returns
% the FIRST 5 and FIRST 6 channels (FP1, FPZ, FP2, AF7, AF3, AFZ), not the ROI.
% The five self-pairs this creates have an undefined dwPLI, hence its NaN rows.
% s18_battery.m and revision/sim are not affected.
%
% WHAT. Same design, seeds and estimators as the three scripts above:
%   1. trial-count equalisation, 200 subsamples, 48 cells, now with dwPLI
%   2. wavelet cycles 4, 5, 7, theta and beta
%   3. estimator cross-check on the first participant, now calling FieldTrip's own
%      functions as s25_fieldtrip_crosscheck.m does for Dataset 1
%   and the full-trial contrast of all 48 cells, to compare with the battery.
% The subsamples use trial sums (matrix products); util_conn_pairs.m computes the
% full-trial values and one subsample per case, and both must agree to 1e-9.
%
% Run:   cd <repo>\revision\channel_fix ; cf2_rerun      (resumable)
% Then:  python cf3_summary.py
% Writes only to revision/channel_fix/results.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(here), 'sim_detect'));
cfg  = sim_detect_config();  bc = config();
out  = fullfile(here, 'results', 'cf2'); if ~isfolder(out), mkdir(out); end
sim_util_path(cfg, {'ft_defaults','ft_prepare_leadfield','ft_prepare_sourcemodel', ...
    'ft_scalpcurrentdensity','ft_convert_units','ft_datatype_sens','ft_connectivity_wpli','ft_connectivity_corr'});
M = load(fullfile(cfg.deriv_dir, 'manifest.mat')); manifest = M.manifest;
[~, G] = sim_detect_prep(cfg, manifest, 'sub-001', []);
roi = [cfg.roi_frontal cfg.roi_temporal];
if ~isequal(upper(G.labels(G.iroi)), upper(roi)), error('wrong channels selected.'); end
fprintf('channels: %s\n', strjoin(G.labels(G.iroi), ' '));

subjects = unique(string(manifest.subject), 'stable');
subjects(subjects == "sub-005") = [];                 % same 22 and same order as before
if numel(subjects) ~= 22, error('%d participants, 22 expected.', numel(subjects)); end

% every transform needed: {type, band or frequency, cycles}
bands = fieldnames(bc.battery.bands)';                % theta beta beta_low beta_high
freqs = unique([bc.battery.wavelet_freqs.theta bc.battery.wavelet_freqs.beta]);
if ~all(ismember([bc.battery.wavelet_freqs.beta_low bc.battery.wavelet_freqs.beta_high], freqs))
    error('a sub-band frequency is missing from the list.');
end
cyc = [4 5 7]; nRep = 200;
meas = {'PLV','dwPLI','ImC'}; refs = {'average','csd'};

tAll = tic; nNew = 0;
for su = 1:22
    f = fullfile(out, [char(subjects(su)) '.mat']);
    if isfile(f), fprintf('%s already done\n', subjects(su)); continue; end
    t0 = tic;
    D = local_load(cfg, manifest, subjects(su), G);
    nlo = sum(~D.isHigh); nhi = sum(D.isHigh); nmin = min(nlo, nhi);
    % column 1 = all trials, columns 2.. = subsamples with the seeds used before
    Wt = {[ones(nlo,1) zeros(nlo,nRep)], [ones(nhi,1) zeros(nhi,nRep)]};
    for rep = 1:nRep
        rng(rep*1000000 + su);
        Wt{1}(randperm(nlo, nmin), rep+1) = 1;
        Wt{2}(randperm(nhi, nmin), rep+1) = 1;
    end
    R = struct('subject', char(subjects(su)), 'n_low', nlo, 'n_high', nhi, 'worst', 0);
    R.eq  = nan(nRep+1, numel(bands), 3, 2, 2);       % rep x band x measure x {hilbert,wavelet} x ref
    R.cyc = nan(numel(cyc), 2, 3, 2);                 % cycles x {theta,beta} x measure x ref
    chk = 1 + randi(nRep);
    for r = 1:2
        X = D.(refs{r});
        for b = 1:numel(bands)
            Z = local_cut(D, X, @(x) hilbert(util_bandpass(x, cfg.srate, bc.battery.bands.(bands{b}), cfg.filt_order_factor).').');
            [V, w] = local_conn(Z, D.isHigh, Wt, G, chk); R.worst = max(R.worst, w);
            R.eq(:,b,:,1,r) = V;
        end
        for c = 1:numel(cyc)
            VF = nan(nRep+1, 3, numel(freqs));
            for i = 1:numel(freqs)
                Z = local_cut(D, X, @(x) local_morlet(x, cfg.srate, freqs(i), cyc(c)));
                if cyc(c) == 5, W = Wt; else, W = {Wt{1}(:,1), Wt{2}(:,1)}; end
                [V, w] = local_conn(Z, D.isHigh, W, G, min(chk, size(W{1},2))); R.worst = max(R.worst, w);
                VF(1:size(V,1),:,i) = V;
            end
            if cyc(c) == 5
                for b = 1:numel(bands)
                    R.eq(:,b,:,2,r) = mean(VF(:,:,ismember(freqs, bc.battery.wavelet_freqs.(bands{b}))), 3);
                end
            end
            R.cyc(c,1,:,r) = mean(VF(1,:,ismember(freqs, bc.battery.wavelet_freqs.theta)), 3);
            R.cyc(c,2,:,r) = mean(VF(1,:,ismember(freqs, bc.battery.wavelet_freqs.beta)), 3);
        end
    end
    if R.worst > 1e-9, error('%s: trial sums differ from util_conn_pairs by %.2e.', subjects(su), R.worst); end
    if any(isnan(R.eq(:))) || any(isnan(R.cyc(:))), error('%s: undefined values.', subjects(su)); end
    if su == 1, local_crosscheck(cfg, D, G, roi, fullfile(here, 'results', 'cf2_crosscheck.csv')); end
    save([f(1:end-4) '_writing.mat'], 'R');
    [ok, msg] = movefile([f(1:end-4) '_writing.mat'], f, 'f'); if ~ok, error('%s', msg); end
    nNew = nNew + 1;
    fprintf('%s done in %.1f min; about %.0f min left\n', subjects(su), toc(t0)/60, toc(tAll)/60/nNew*(22-su));
end

% ---- one tidy table; rep 0 = all trials ----
fid = fopen(fullfile(here, 'results', 'cf2_contrasts.csv'), 'w');
fprintf(fid, 'analysis,subject,band,measure,decomposition,reference,n_cycles,rep,value\n');
dec = {'hilbert','wavelet'}; tb = {'theta','beta'}; worst = 0;
for su = 1:22
    L = load(fullfile(out, [char(subjects(su)) '.mat'])); R = L.R; worst = max(worst, R.worst);
    for b = 1:numel(bands), for m = 1:3, for d = 1:2, for r = 1:2 %#ok<ALIGN>
        nc = 5*(d == 2);
        fprintf(fid, ['equalise,' R.subject ',' bands{b} ',' meas{m} ',' dec{d} ',' refs{r} ',' num2str(nc) ',%d,%.17g\n'], ...
            [0:nRep; R.eq(:,b,m,d,r)']);
    end, end, end, end
    for c = 1:numel(cyc), for b = 1:2, for m = 1:3, for r = 1:2 %#ok<ALIGN>
        fprintf(fid, 'cycles,%s,%s,%s,wavelet,%s,%d,0,%.17g\n', R.subject, tb{b}, meas{m}, refs{r}, cyc(c), R.cyc(c,b,m,r));
    end, end, end, end
end
fclose(fid);
fprintf('\nALL DONE in %.1f min. Largest difference from util_conn_pairs: %.2e\nNow run: python cf3_summary.py\n', toc(tAll)/60, worst);
end

% ======================= local functions =======================
function D = local_load(cfg, manifest, subj, G)
    % ROI rows of every run plus the good trials, in the order used before
    keys = manifest.key(manifest.subject == subj); win = round(cfg.maint_window * cfg.srate);
    D = struct('wlen', win(2)-win(1)+1, 'isHigh', logical([]), 'run', [], 'start', []);
    for k = 1:numel(keys)
        [~, EEG] = evalc('pop_loadset(''filename'',[char(keys(k)) ''_clean.set''],''filepath'',cfg.deriv_dir)');
        if ~isequal(reshape({EEG.chanlocs.labels},1,[]), G.labels), error('%s: montage differs.', keys(k)); end
        T = load(fullfile(cfg.deriv_dir, [char(keys(k)) '_trials.mat']));
        X = double(EEG.data);
        D.average{k} = X(G.iroi,:);
        D.csd{k}     = G.Crow * (X - mean(X,1));
        if isempty(T.trials), continue; end
        sel = T.trials([T.trials.good]);
        if isempty(sel), continue; end
        D.isHigh = [D.isHigh strcmp({sel.load}, 'high')];
        D.run    = [D.run repmat(k, 1, numel(sel))];
        D.start  = [D.start [sel.lock_sample] + win(1)];
    end
end

function Z = local_cut(D, X, transform)
    Z = complex(zeros(size(X{1},1), D.wlen, numel(D.run)));
    for k = unique(D.run)
        Y = transform(X{k});
        for t = find(D.run == k), Z(:,:,t) = Y(:, D.start(t) + (0:D.wlen-1)); end
    end
end

function [V, worst] = local_conn(Z, isHigh, Wt, G, chk)
    % high - low, mean over pairs, for every weight column: nCol x {PLV,dwPLI,ImC}
    A = cell(1,2); worst = 0; sel = {find(~isHigh), find(isHigh)};
    for c = 1:2
        seg = Z(:,:,sel{c}); W = Wt{c}; n = sum(W,1); [~, wl, nt] = size(seg);
        P = zeros(numel(G.fr)*numel(G.te), size(W,2), 3); p = 0;
        for i = G.fr
            zi = reshape(seg(i,:,:), wl, nt); si = sum(abs(zi).^2, 1) * W;
            for j = G.te
                p = p + 1;
                zj = reshape(seg(j,:,:), wl, nt); X = zi .* conj(zj); im = imag(X);
                P(p,:,1) = mean(abs((X ./ abs(X)) * W) ./ n, 1);
                s = im*W; a = abs(im)*W; q = (im.^2)*W;
                P(p,:,2) = mean((s.^2 - q) ./ (a.^2 - q), 1, 'omitnan');
                P(p,:,3) = imag((sum(X,1)*W) ./ sqrt(si .* (sum(abs(zj).^2,1)*W)));
            end
        end
        for col = unique([1 chk])                     % against the battery's own estimators
            [plv, dw, imc] = util_conn_pairs(seg(:,:,W(:,col) == 1), G.fr, G.te);
            worst = max(worst, max(abs([plv(:) dw(:) imc(:)] - reshape(P(:,col,:), [], 3)), [], 'all'));
        end
        A{c} = reshape(mean(P, 1), [], 3);
    end
    V = A{2} - A{1};
end

function Z = local_morlet(data, srate, fc, n_cycles)
    % lines as s18_battery.m / s16_wavelet_beta.m
    sigma_t = n_cycles / (2*pi*fc);
    t = -3*sigma_t : 1/srate : 3*sigma_t;
    wavelet = exp(2i*pi*fc.*t) .* exp(-t.^2/(2*sigma_t^2));
    wavelet = wavelet / sqrt(sum(abs(wavelet).^2));
    Z = zeros(size(data));
    for ch = 1:size(data,1), Z(ch,:) = conv(data(ch,:), wavelet, 'same'); end
end

function local_crosscheck(cfg, D, G, roi, f)
    % theta, Hilbert, average reference. FieldTrip calls as s25_fieldtrip_crosscheck.m.
    Z = local_cut(D, D.average, @(x) hilbert(util_bandpass(x, cfg.srate, cfg.bands.theta, cfg.filt_order_factor).').');
    fid = fopen(f, 'w'); fprintf(fid, 'condition,pair,measure,battery,reference_value,method\n'); cn = {'low','high'};
    for c = 1:2
        seg = Z(:,:,D.isHigh == (c==2)); [nR, wl, nt] = size(seg);
        [plv, dw, imc] = util_conn_pairs(seg, G.fr, G.te);
        w = ft_connectivity_wpli(permute(seg,[3 1 2]), 'debias', true, 'dojack', false, 'isunivariate', true, 'cumtapcnt', ones(nt,1));
        F = reshape(permute(seg,[2 3 1]), wl*nt, nR);
        fq = struct('label', {roi(:)}, 'freq', 5.5, 'dimord', 'rpttap_chan_freq', 'fourierspctrm', F, 'cumtapcnt', repmat(wl,nt,1));
        fq = ft_checkdata(fq, 'cmbstyle', 'fullfast');
        co = ft_connectivity_corr(reshape(fq.crsspctrm,[1 nR nR]), 'dimord','rpt_chan_chan','complex','imag','pownorm',true,'hasjack',false);
        co = reshape(co, nR, nR); ph = angle(seg); p = 0;
        for i = G.fr
            for j = G.te
                p = p + 1; e = exp(1i*reshape(ph(i,:,:) - ph(j,:,:), wl, nt)); s = [cn{c} ',' roi{i} '-' roi{j}];
                fprintf(fid, '%s,PLV,%.17g,%.17g,direct phase difference\n', s, plv(p), mean(abs(mean(e,2))));
                fprintf(fid, '%s,PLV_pooled,%.17g,%.17g,samples and trials pooled\n', s, plv(p), abs(mean(e(:))));
                fprintf(fid, '%s,dwPLI,%.17g,%.17g,ft_connectivity_wpli\n', s, dw(p), mean(reshape(real(w(i,j,:)),[],1), 'omitnan'));
                fprintf(fid, '%s,ImC,%.17g,%.17g,ft_connectivity_corr\n', s, imc(p), co(i,j));
            end
        end
    end
    fclose(fid);
end
