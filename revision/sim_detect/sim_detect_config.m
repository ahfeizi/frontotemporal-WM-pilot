function cfg = sim_detect_config()
% sim_detect_config.m -- constants for the detectable-coupling pilot, Stage 1.
%
% Everything not listed here comes unchanged from ../sim/sim_inject_config.m
% (bands, ROIs, filter, window, injection sites, 90 deg, 0.5 x ROI amplitude,
% seed_base). Outputs and the cache go to revision/sim_detect only.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(here), 'sim'));
cfg = sim_inject_config();
addpath(cfg.repo_root);                 % util_bandpass.m, util_conn_pairs.m
addpath(cfg.shared_sim_dir);            % sim_util_path.m, sim_util_csd.m, sim_util_stats.m

cfg.old_out_dir   = cfg.out_dir;        % saved curve, read only
cfg.old_cache_dir = cfg.cache_dir;      % saved forward model and CSD operator, read only
cfg.out_dir   = fullfile(here, 'results');
cfg.cache_dir = fullfile(here, 'cache');
cfg.s1_dir    = fullfile(cfg.out_dir, 'stage1');     % one .mat per participant

cfg.bands_used = {'theta'};
% 0.25 is only for the comparison with the saved curve; kappa80 uses the other seven.
cfg.kappas     = [0 0.1 0.2 0.25 0.3 0.4 0.5 0.7];
cfg.kappas_k80 = [0 0.1 0.2 0.3 0.4 0.5 0.7];
cfg.kappas_rep = [0 0.25 0.5];
cfg.designs    = {'A_same_trials','B_different_trials'};
cfg.n_rep      = 200;                   % 1-100 have the seeds of the saved curve
cfg.n_rep_old  = 100;
cfg.save_every = 25;                    % repetitions between saves
cfg.target_detect = 0.80;
cfg.n_boot     = 2000;
cfg.boot_seed  = 20261230;
cfg.n_infer_check = 200;
end
