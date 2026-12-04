function merge_archives(partial_dir, output_h5_file, checkpoint_mat_file)
% MERGE_ARCHIVES Combines every partial_arch_*.mat produced by
% run_one_campaign.m (one SLURM array task each) into a single archive,
% then writes the final HDF5 dataset + dictionary.
%
% Submit this as a SLURM job that depends on the array job finishing:
%   sbatch --dependency=afterany:<array_job_id> merge_submit.sh
%
% Each partial archive's records are re-inserted into a fresh combined
% archive via archive_insert, reusing its own stored raw_X and a
% reconstructed minimal "campaign" struct (data/mu/revmax/windows/scale)
% pulled from that partial archive's own arch.campaigns metadata -- this
% re-runs the existing dedup/crowding/consistency pipeline rather than
% duplicating it, so merged results get the same guarantees as a
% single-process run would have given.

addpath('core', 'lib');

if nargin < 1 || isempty(partial_dir), partial_dir = 'partial_archives'; end
if nargin < 2 || isempty(output_h5_file), output_h5_file = 'mgadsm_pilot_5k.h5'; end
if nargin < 3 || isempty(checkpoint_mat_file), checkpoint_mat_file = 'archive_checkpoint_5k.mat'; end

files = dir(fullfile(partial_dir, 'partial_arch_*.mat'));
if isempty(files)
    error('merge_archives:NoPartials', 'No partial archives found in %s', partial_dir);
end

arch_opts = struct();
arch_opts.max_per_cell   = 4;
arch_opts.max_per_family = 25;
arch_opts.min_canon_dist = 2.5e-2;
arch_opts.feas_threshold = 25;
arch_opts.code_version   = 'HGGA-QD-v1.5-NOVA-Array-Merged-DvMax25-7Targets-2Phase';

arch = archive_init(arch_opts);
total_evals_accum = 0;
n_partials = numel(files);

for f = 1:n_partials
    S = load(fullfile(files(f).folder, files(f).name), 'arch', 'total_evals_accum');
    sub_arch = S.arch;
    total_evals_accum = total_evals_accum + S.total_evals_accum;

    if isempty(sub_arch.records)
        continue;
    end

    % Build a campaign_id -> pseudo-campaign lookup from this partial's
    % own registered campaign metadata (written by archive_insert's
    % register_campaign_if_needed).
    camp_lookup = containers.Map('KeyType', 'double', 'ValueType', 'any');
    for cc = 1:numel(sub_arch.campaigns)
        c = sub_arch.campaigns(cc);
        pc = struct();
        pc.data            = c.data;
        pc.mu              = c.mu;
        pc.revmax          = c.revmax;
        pc.config          = struct('name', c.name);
        pc.MJD2000_L       = c.MJD2000_L;
        pc.MJD2000_A       = c.MJD2000_A;
        pc.jdate_L_range   = c.MJD2000_L + 2451544.5;
        pc.jdate_A_range   = c.MJD2000_A + 2451544.5;
        pc.N_dv            = c.N_dv;
        pc.ncdv            = c.ncdv;
        pc.nddv            = c.nddv;
        pc.tof_max_const   = c.tof_max_const;
        pc.LB              = c.LB(:);
        pc.UB              = c.UB(:);
        if isfield(c, 'effective_scale') && ~isempty(c.effective_scale)
            pc.effective_scale = c.effective_scale;
        else
            pc.effective_scale = ones(1, size(c.data, 2)); % fallback, see archive_insert warning path
        end
        if isfield(c, 'tof_tot_range')
            pc.tof_tot_range = c.tof_tot_range;
        else
            pc.tof_tot_range = [];
        end
        camp_lookup(c.campaign_id) = pc;
    end

    for r = 1:numel(sub_arch.records)
        rec = sub_arch.records(r);
        if ~isKey(camp_lookup, rec.campaign_id)
            warning('merge_archives:MissingCampaign', ...
                'Record %d in %s references unregistered campaign_id %d; skipping.', ...
                r, files(f).name, rec.campaign_id);
            continue;
        end
        pc = camp_lookup(rec.campaign_id);
        prov = struct('campaign_id', rec.campaign_id, 'seed', rec.seed, 'gen', rec.generation);
        arch = archive_insert(arch, rec.raw_X, rec.total_dv, pc, prov);
    end

    fprintf('[Merge %d/%d] %s: +%d candidate records processed (running total: %d)\n', ...
        f, n_partials, files(f).name, numel(sub_arch.records), numel(arch.records));
end

stats = archive_stats(arch, true);
stats.total_evals      = total_evals_accum;
stats.evals_per_unique  = total_evals_accum / max(1, numel(arch.records));

write_dataset(arch, output_h5_file);
save(checkpoint_mat_file, 'arch', 'stats', 'total_evals_accum', '-v7.3');

fprintf('\nMerged %d partial archives (%d records) -> %s\n', ...
    n_partials, numel(arch.records), output_h5_file);
end
