function r1_preprocess(max_new)
% r1_preprocess -- rebuild derivatives\ftc\<key>_clean.set, resumable.
%
%   r1_preprocess(4)   the four runs of sub-001, with a projected total. Then
%                      s02_epoch, s03_connectivity and r2_compare.py --partial
%                      test that participant before the long run.
%   r1_preprocess      all remaining runs
%
% The manifest is rewritten after every call and lists the finished runs only.
%
% The processing steps are those of s01_preprocess.m, in the same order with the
% same arguments. Added here: resume, timing, a check that the run order equals
% the saved results\manifest.csv, and a log of the interpolated channels.
%
% Resuming cannot change a result: in this EEGLAB install clean_channels.m,
% runica.m and ICLabel each reset the random stream themselves for every run.

if nargin < 1, max_new = Inf; end
here = fileparts(mfilename('fullpath'));
repo = fileparts(fileparts(fileparts(here)));
old_dir = cd(repo); restore = onCleanup(@() cd(old_dir)); % config.m uses relative paths
cfg = config();
cfg.eeglab_dir = 'C:\Users\Amirhossein\Documents\eeglab2023.0';   % EDIT; as sim_inject_config.m
% EEGLAB's BIDS import writes its own copy of the data (5.64 GiB last time). It
% goes to E: because D: cannot hold it as well; delete it once the rebuild is done.
import_dir = 'E:\ds004117_eeglab_import';                          % EDIT
addpath(cfg.eeglab_dir); eeglab nogui;
% The original June 2026 run used single precision; option_single was set to 0
% later (2026-09-03, for Pilot 3). ICA amplifies the difference, so insist on it.
if local_option_single() ~= 1
    error(['EEGLAB is set to double precision, the original run used single. Run ' ...
        'pop_editoptions(''option_single'', 1) first, and set it back to 0 when the rebuild is done.']);
end
if ~isfolder(cfg.deriv_dir), mkdir(cfg.deriv_dir); end

f_done = fullfile(cfg.deriv_dir, 'r1_done.txt');
f_chan = fullfile(cfg.deriv_dir, 'r1_interpolated_channels.csv');
done = {};
if isfile(f_done)
    done = strtrim(splitlines(fileread(f_done)));
    done = done(~cellfun(@isempty, done));
elseif ~isempty(dir(fullfile(cfg.deriv_dir, '*_clean.set')))
    error('%s already holds _clean.set files this script did not write. Nothing was changed.', cfg.deriv_dir);
end

ref = readtable(fullfile(repo, 'results', 'manifest.csv'), 'TextType', 'string', 'Delimiter', ',');
if ~isfolder(import_dir), mkdir(import_dir); local_space(import_dir, 6.5); end
local_space(cfg.deriv_dir, 4.5 * (1 - numel(done)/height(ref)) + 0.5);
[~, ALLEEG] = pop_importbids(cfg.bids_dir, 'bidsevent','on', 'bidschanloc','on', 'outputdir',import_dir);
nAll = numel(ALLEEG);

% ---- the run order must be the old one, because it defines the keys ----
keys = strings(nAll, 1); subs = strings(nAll, 1);
for s = 1:nAll
    subj = ALLEEG(s).subject; if isempty(subj), subj = sprintf('s%02d', s); end
    if ~startsWith(subj,'sub-'), subj = ['sub-' subj]; end
    subs(s) = string(subj);
    keys(s) = string(sprintf('%s_d%03d', subj, s));
end
if ~isequal(keys, ref.key)
    error('The %d imported runs do not match the %d keys of results\\manifest.csv.', nAll, height(ref));
end
fprintf('%d runs, same keys and order as results\\manifest.csv; %d already done\n', nAll, numel(done));

nNew = 0; mins = [];
for s = 1:nAll
    key = char(keys(s));
    if ismember(key, done) && isfile(fullfile(cfg.deriv_dir, [key '_clean.set'])), continue; end
    if nNew >= max_new, break; end
    t0 = tic;
    fprintf('\n=== %s  (%d/%d) ===\n', key, s, nAll);

    % ---------------- s01_preprocess.m, unchanged from here ----------------
    EEG = eeg_checkset(ALLEEG(s), 'loaddata');
    if EEG.srate ~= cfg.resample_hz, EEG = pop_resample(EEG, cfg.resample_hz); end
    EEG = pop_eegfiltnew(EEG, 'locutoff', cfg.hp_hz);
    EEG = pop_eegfiltnew(EEG, 'hicutoff', cfg.lp_hz);
    if ~isempty(cfg.line_hz)
        EEG = pop_cleanline(EEG, 'linefreqs', cfg.line_hz, 'bandwidth', 2);
    end

    EEG.urchanlocs = EEG.chanlocs;
    EEG = pop_clean_rawdata(EEG, 'FlatlineCriterion',5, 'ChannelCriterion',0.8, ...
        'LineNoiseCriterion',4, 'Highpass','off', 'BurstCriterion',20, ...
        'WindowCriterion','off', 'BurstRejection','off', 'Distance','Euclidian');
    interpolated = setdiff({EEG.urchanlocs.labels}, {EEG.chanlocs.labels}, 'stable');  % log only

    dataRank = sum(eig(cov(double(EEG.data'))) > 1e-7);
    EEG = pop_runica(EEG, 'icatype','runica', 'extended',1, 'pca', dataRank);
    EEG = pop_iclabel(EEG, 'default');
    EEG = pop_icflag(EEG, [NaN NaN; 0.8 1; 0.8 1; 0.8 1; 0.8 1; NaN NaN; NaN NaN]);
    EEG = pop_subcomp(EEG, [], 0);

    EEG = pop_interp(EEG, EEG.urchanlocs, 'spherical');
    EEG = pop_reref(EEG, []);
    if ~isa(EEG.data, 'single'), error('%s: the data became double precision; not saved.', key); end  % check only
    pop_saveset(EEG, 'filename', [key '_clean.set'], 'filepath', cfg.deriv_dir);
    % ---------------- end of the s01_preprocess.m steps ----------------

    if ~isfile(f_chan), local_append(f_chan, 'key,n_interpolated,channels,data_rank'); end
    local_append(f_chan, sprintf('%s,%d,%s,%d', key, numel(interpolated), strjoin(interpolated, ' '), dataRank));
    local_append(f_done, key);            % last: a listed run is a finished run
    done{end+1} = key; %#ok<AGROW>
    ALLEEG(s).data = []; clear EEG;

    nNew = nNew + 1; mins(end+1) = toc(t0)/60; %#ok<AGROW>
    left = nAll - numel(done);
    fprintf('%s took %.1f min; %d run(s) left, projected %.1f h\n', key, mins(end), left, left*mean(mins)/60);
end

ok = ismember(keys, string(done));
manifest = table(keys(ok), subs(ok), keys(ok) + "_clean.set", 'VariableNames', {'key','subject','clean_file'});
writetable(manifest, fullfile(cfg.deriv_dir,'manifest.csv'));
save(fullfile(cfg.deriv_dir,'manifest.mat'),'manifest');
if all(ok)
    fprintf('\nPreprocessing complete: %d runs, %d participants. Next: s02_epoch, then s03_connectivity.\n', ...
        nAll, numel(unique(subs)));
else
    fprintf('\nPARTIAL: %d of %d runs done, and the manifest lists only those.\n', sum(ok), nAll);
end
end

function local_append(f, line)
    fid = fopen(f, 'a');
    if fid < 0, error('cannot open %s', f); end
    fprintf(fid, '%s\n', line);
    fclose(fid);
end

function local_space(folder, need)
    free = java.io.File(folder).getUsableSpace() / 2^30;
    fprintf('%s: %.1f GiB free, %.1f needed\n', folder, free, need);
    if free < need, error('Not enough free space on the drive of %s.', folder); end
end

function v = local_option_single()
    % In its own function because eeglab_options is a script that sets many variables.
    eeglab_options;
    v = option_single;
end
