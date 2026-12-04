%% GENERATE_PILOT_5K.M (NOVA Cluster Edition - 5,000 Trajs, dv <= 25 km/s)
% CHANGELOG (this revision):
%   - feas_threshold raised 20 -> 25 km/s (per-component Delta_v bounds
%     widened correspondingly in campaign_design.m's get_target_envelope).
%   - targets expanded from 4 to 7 (every planet except Earth): Mercury,
%     Venus, Mars, Jupiter, Saturn, Uranus, Neptune. Quota recomputed
%     per-target accordingly.
%   - Each campaign/seed now runs run_two_phase_hgga.m instead of a single
%     run_short_hgga.m call: Phase 1 (zero-DSM, wide) finds the sequence,
%     Phase 2 (narrowed, designated-leg DSM only) refines it. Both
%     phases' feasible harvests are archive_insert'ed, each against its
%     own campaign struct (phase 2 uses a +100000 campaign_id offset so
%     its data matrix/N_dv are recorded distinctly in the archive).
%   - This script remains usable for a single interactive/local run, but
%     Step D's actual cluster scale-out is a SLURM job array over
%     run_one_campaign.m + a merge step (merge_archives.m), NOT this
%     script's internal UseParallel pool. See run_one_campaign.m.

clear; clc;
addpath('core', 'lib');

%% 0. Start Local Parallel Pool (optional, for interactive/single-node use only)
n_workers = str2double(getenv('SLURM_CPUS_PER_TASK'));
if isnan(n_workers) || n_workers < 1
    n_workers = feature('numcores');
end

poolobj = gcp('nocreate');
if isempty(poolobj) && n_workers > 1
    c = parcluster('local');
    job_scratch = fullfile(pwd, sprintf('slurm_parpool_%s', getenv('SLURM_JOB_ID')));
    if ~exist(job_scratch, 'dir'), mkdir(job_scratch); end
    c.JobStorageLocation = job_scratch;
    parpool(c, n_workers);
end

%% 1. Target Dataset Size & Archive Settings
target_unique_trajs = 5000;
output_h5_file      = 'mgadsm_pilot_5k.h5';
checkpoint_mat_file = 'archive_checkpoint_5k.mat';

arch_opts = struct();
arch_opts.max_per_cell   = 4;
arch_opts.max_per_family = 25;
arch_opts.min_canon_dist = 2.5e-2;
arch_opts.feas_threshold = 25;     % <-- raised from 20
arch_opts.code_version   = 'HGGA-QD-v1.5-NOVA-Pilot5k-DvMax25-7Targets-2Phase';

arch = archive_init(arch_opts);

%% 2. Space-Filling Campaign Pool
num_campaigns = 600;

design_opts = struct();
design_opts.seed              = 2026;
design_opts.method            = 'sobol';
design_opts.targets           = [1, 2, 4, 5, 6, 7, 8]; % Mercury, Venus, Mars, Jupiter, Saturn, Uranus, Neptune
design_opts.swingby_min       = 0;
design_opts.swingby_max       = 4;
design_opts.zero_dsm_frac     = 0.20;
design_opts.two_dsm_leg_frac  = 0.15;
design_opts.launch_year_range = [2000, 2028];

campaigns = campaign_design(num_campaigns, design_opts);

%% 3. Per-Target Quotas & Short HGGA Harvester Options
n_targets     = numel(design_opts.targets);
target_quota  = ceil(target_unique_trajs / n_targets); % ~714 each across 7 targets
target_counts = containers.Map(num2cell(design_opts.targets), ...
                               num2cell(zeros(1, n_targets)));

two_phase_opts = struct();
two_phase_opts.feas_threshold  = arch_opts.feas_threshold;
two_phase_opts.phase1.PopulationSize = 100;
two_phase_opts.phase1.MaxGenerations = 12;   % cheap structural search
two_phase_opts.phase2.PopulationSize = 100;
two_phase_opts.phase2.MaxGenerations = 18;   % refinement on fixed structure
two_phase_opts.narrow_tof_frac  = 0.25;
two_phase_opts.narrow_date_days = 20;

seeds_per_campaign = 2;

fprintf('======================================================================\n');
fprintf(' Starting NOVA Two-Phase HGGA 5k Run (Target: %d trajs | Workers: %d | dv <= %.1f)\n', ...
        target_unique_trajs, n_workers, arch_opts.feas_threshold);
fprintf(' Per-Planet Quota: %d each for Targets [%s]\n', ...
        target_quota, num2str(design_opts.targets));
fprintf('======================================================================\n');

t_start = tic;
run_counter = 0;
total_evals_accum = 0;

%% 4. Main Harvesting & Quota-Balanced Archiving Loop
for c_idx = 1:numel(campaigns)
    all_quotas_met = true;
    for t_val = design_opts.targets
        if target_counts(t_val) < target_quota
            all_quotas_met = false;
            break;
        end
    end
    if all_quotas_met
        fprintf('\n[DONE] All %d target planets reached their quota of %d!\n', ...
                n_targets, target_quota);
        break;
    end

    camp = campaigns(c_idx);
    tp   = camp.config.Target_planet;

    if target_counts(tp) >= target_quota
        continue;
    end

    for s_idx = 1:seeds_per_campaign
        if target_counts(tp) >= target_quota
            break;
        end

        run_counter = run_counter + 1;
        tp_opts = two_phase_opts;
        tp_opts.phase1.seed = 1000 * c_idx + s_idx;
        tp_opts.phase2.seed = 1000 * c_idx + s_idx + 1;
        if ~isempty(camp.designated_legs)
            dsm_tag = sprintf('DSM-L%s', num2str(camp.designated_legs));
        elseif camp.is_zero_dsm
            dsm_tag = 'ZeroDSM';
        else
            dsm_tag = 'NoDSM';
        end

        tp_res = run_two_phase_hgga(camp, tp_opts);

        n_added = 0; n_replaced = 0;
        p1_evals = 0; p2_evals = 0;

        if ~isempty(tp_res.phase1_result) && ~isempty(tp_res.phase1_result.harvest_X)
            p1_evals = tp_res.phase1_result.total_evals;
            prov1 = struct('campaign_id', tp_res.phase1_campaign.campaign_id, ...
                           'seed', tp_opts.phase1.seed, 'gen', tp_res.phase1_result.harvest_gen);
            [arch, rep1] = archive_insert(arch, tp_res.phase1_result.harvest_X, ...
                tp_res.phase1_result.harvest_F, tp_res.phase1_campaign, prov1);
            n_added = n_added + rep1.inserted;
            n_replaced = n_replaced + rep1.replaced;
        end

        if ~isempty(tp_res.phase2_result) && ~isempty(tp_res.phase2_result.harvest_X)
            p2_evals = tp_res.phase2_result.total_evals;
            prov2 = struct('campaign_id', tp_res.phase2_campaign.campaign_id, ...
                           'seed', tp_opts.phase2.seed, 'gen', tp_res.phase2_result.harvest_gen);
            [arch, rep2] = archive_insert(arch, tp_res.phase2_result.harvest_X, ...
                tp_res.phase2_result.harvest_F, tp_res.phase2_campaign, prov2);
            n_added = n_added + rep2.inserted;
            n_replaced = n_replaced + rep2.replaced;
        end

        total_evals_accum = total_evals_accum + p1_evals + p2_evals;
        target_counts(tp) = target_counts(tp) + n_added;

        elapsed_min = toc(t_start) / 60;
        fprintf(['[Run %03d | Camp %03d (P%d %s)] Evals(P1+P2): %4d+%4d | ', ...
                 'New: +%2d (Swap: %2d) | P%d: %4d/%d | Total: %4d (%.1f min)\n'], ...
                run_counter, c_idx, tp, dsm_tag, p1_evals, p2_evals, ...
                n_added, n_replaced, tp, target_counts(tp), target_quota, ...
                numel(arch.records), elapsed_min);

        if s_idx == 1 && n_added == 0 && p1_evals == 0
            break; % phase 1 itself produced nothing; skip to next campaign
        end
    end

    if mod(c_idx, 10) == 0
        save(checkpoint_mat_file, 'arch', 'campaigns', 'total_evals_accum', 'target_counts', '-v7.3');
    end
end

%% 5. Compute Diversity Statistics & Export HDF5
stats = archive_stats(arch, true);
evals_per_unique = total_evals_accum / max(1, numel(arch.records));
stats.total_evals      = total_evals_accum;
stats.evals_per_unique = evals_per_unique;

write_dataset(arch, output_h5_file);
save(checkpoint_mat_file, 'arch', 'campaigns', 'stats', 'total_evals_accum', 'target_counts', '-v7.3');

delete(gcp('nocreate'));
if exist('job_scratch', 'var') && exist(job_scratch, 'dir')
    rmdir(job_scratch, 's');
end

fprintf('\n======================================================================\n');
fprintf(' NOVA Two-Phase Pilot Dataset Complete! Exported to: %s\n', output_h5_file);
fprintf(' Total Wall Time: %.2f min | Evals per Unique Trajectory: %.2f\n', ...
        toc(t_start)/60, evals_per_unique);
fprintf('======================================================================\n');
