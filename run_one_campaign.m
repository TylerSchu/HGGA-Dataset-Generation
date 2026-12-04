function run_one_campaign(task_id)
% RUN_ONE_CAMPAIGN Entry point for one SLURM array task. Builds the single
% campaign assigned to this task_id, runs the two-phase HGGA search on it
% (both seeds), inserts results into a FRESH small archive local to this
% task, and writes that archive to its own partial file. A separate merge
% step (merge_archives.m) later combines every partial file into one
% archive and calls write_dataset once.
%
% This is what "Step D" scale-out looks like concretely: this whole
% function is one independent `matlab -batch` process per array index,
% submitted as e.g.:
%   sbatch --array=1-600 array_submit.sh
% with array_submit.sh calling:
%   matlab -batch "run_one_campaign(${SLURM_ARRAY_TASK_ID})"
% No parpool is shared across tasks; each task is fully independent, so
% parallelism comes from the SLURM scheduler running up to 600 of these
% at once across the cluster's nodes, not from one node's core count.
%
% Input:
%   task_id - integer, 1..num_campaigns, taken from SLURM_ARRAY_TASK_ID

addpath('core', 'lib');

num_campaigns = 600;
design_opts = struct();
design_opts.seed              = 2026;
design_opts.method            = 'sobol';
design_opts.targets           = [1, 2, 4, 5, 6, 7, 8];
design_opts.swingby_min       = 0;
design_opts.swingby_max       = 4;
design_opts.zero_dsm_frac     = 0.20;
design_opts.two_dsm_leg_frac  = 0.15;
design_opts.launch_year_range = [2000, 2028];

% Deterministic: every task rebuilds the SAME full campaign pool (cheap,
% no GA involved) and just picks out its own index, so no coordination
% file is needed to agree on campaign definitions across tasks.
campaigns = campaign_design(num_campaigns, design_opts);

if task_id < 1 || task_id > numel(campaigns)
    error('run_one_campaign:BadTaskId', 'task_id %d out of range 1..%d', task_id, numel(campaigns));
end
camp = campaigns(task_id);

arch_opts = struct();
arch_opts.max_per_cell   = 4;
arch_opts.max_per_family = 25;
arch_opts.min_canon_dist = 2.5e-2;
arch_opts.feas_threshold = 25;
arch_opts.code_version   = 'HGGA-QD-v1.5-NOVA-Array-DvMax25-7Targets-2Phase';

arch = archive_init(arch_opts);

two_phase_opts = struct();
two_phase_opts.feas_threshold  = arch_opts.feas_threshold;
two_phase_opts.phase1.PopulationSize = 100;
two_phase_opts.phase1.MaxGenerations = 12;
two_phase_opts.phase2.PopulationSize = 100;
two_phase_opts.phase2.MaxGenerations = 18;
two_phase_opts.narrow_tof_frac  = 0.25;
two_phase_opts.narrow_date_days = 20;

seeds_per_campaign = 2;
total_evals_accum = 0;

for s_idx = 1:seeds_per_campaign
    tp_opts = two_phase_opts;
    tp_opts.phase1.seed = 1000 * task_id + s_idx;
    tp_opts.phase2.seed = 1000 * task_id + s_idx + 1;

    tp_res = run_two_phase_hgga(camp, tp_opts);

    if ~isempty(tp_res.phase1_result) && ~isempty(tp_res.phase1_result.harvest_X)
        total_evals_accum = total_evals_accum + tp_res.phase1_result.total_evals;
        prov1 = struct('campaign_id', tp_res.phase1_campaign.campaign_id, ...
                       'seed', tp_opts.phase1.seed, 'gen', tp_res.phase1_result.harvest_gen);
        arch = archive_insert(arch, tp_res.phase1_result.harvest_X, ...
            tp_res.phase1_result.harvest_F, tp_res.phase1_campaign, prov1);
    end

    if ~isempty(tp_res.phase2_result) && ~isempty(tp_res.phase2_result.harvest_X)
        total_evals_accum = total_evals_accum + tp_res.phase2_result.total_evals;
        prov2 = struct('campaign_id', tp_res.phase2_campaign.campaign_id, ...
                       'seed', tp_opts.phase2.seed, 'gen', tp_res.phase2_result.harvest_gen);
        arch = archive_insert(arch, tp_res.phase2_result.harvest_X, ...
            tp_res.phase2_result.harvest_F, tp_res.phase2_campaign, prov2);
    end
end

out_dir = 'partial_archives';
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
out_file = fullfile(out_dir, sprintf('partial_arch_%04d.mat', task_id));
save(out_file, 'arch', 'camp', 'total_evals_accum', '-v7.3');

fprintf('[Task %04d] Target=%d DesignatedLegs=[%s] Records=%d Evals=%d -> %s\n', ...
    task_id, camp.config.Target_planet, num2str(camp.designated_legs), ...
    numel(arch.records), total_evals_accum, out_file);
end
