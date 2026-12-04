function [arch, report] = archive_insert(arch, X_batch, F_batch, campaign, prov)
% ARCHIVE_INSERT Processes a batch of candidate chromosomes (e.g., from
% run_short_hgga), deduplicates via canonical hash, reconstructs novel
% trajectories, and inserts/replaces entries in the QD archive.
%
% Inputs:
%   arch     - Archive struct from archive_init
%   X_batch  - N x N_dv matrix of raw chromosomes
%   F_batch  - (Optional) N x 1 vector of fitness scores
%   campaign - Campaign struct from build_campaign
%   prov     - (Optional) provenance struct:
%                .campaign_id (default: 1)
%                .seed        (default: 1)
%                .gen         (N x 1 vector or scalar generation number, default: 0)
%
% CHANGELOG (this revision):
%   - BUG FIX: previously, scale_span was computed from campaign.UB -
%     campaign.LB (raw chromosome X space) but then passed into
%     evaluate_cell_replacement as a throwaway argument ("~") that was
%     never used -- every crowding/replacement distance was a raw,
%     unnormalized Euclidean distance mixing MJD2000 dates (~O(1e3)),
%     TOF days, km/s impulses, radians, and integer planet IDs. That
%     distance was effectively blind to differences in swing-by
%     geometry, DSM epoch, or thrust vectors, and dominated by whichever
%     raw dimension happened to have the largest numeric range.
%   - FIX: both the near-duplicate-in-cell check and
%     evaluate_cell_replacement now divide every coordinate by
%     campaign.effective_scale (built in build_campaign.m to match the
%     effective_vec/canon_vec layout) before taking a norm, so every
%     dimension contributes on a comparable, dimensionless footing.
%   - Campaign registration now also stores tof_tot_range and
%     effective_scale for later reuse/auditing (e.g. by archive_stats.m).

if nargin < 3, F_batch = []; end
if nargin < 5 || isempty(prov), prov = struct(); end
if ~isfield(prov, 'campaign_id'), prov.campaign_id = 1; end
if ~isfield(prov, 'seed'),        prov.seed        = 1; end
if ~isfield(prov, 'gen'),         prov.gen         = zeros(size(X_batch, 1), 1); end

n_cand = size(X_batch, 1);
if isscalar(prov.gen)
    gen_vec = repmat(prov.gen, n_cand, 1);
else
    gen_vec = prov.gen(:);
end

% Register campaign metadata if not already stored
arch = register_campaign_if_needed(arch, campaign, prov.campaign_id);

report = struct('submitted', n_cand, 'inserted', 0, 'replaced', 0, ...
                'duplicates', 0, 'infeasible', 0, 'crowded', 0);

% Normalized per-dimension scale vector, matching the effective_vec /
% canon_vec column layout (see build_campaign.m). Replaces the old
% raw-X-space scale_span, which never matched canon_vec's layout and
% was discarded by evaluate_cell_replacement anyway.
if isfield(campaign, 'effective_scale') && ~isempty(campaign.effective_scale)
    scale_vec = campaign.effective_scale;
else
    % Backward-compatible fallback for campaigns built before this patch:
    % fall back to a uniform scale (equivalent to the old unnormalized
    % behavior) rather than erroring, but warn once.
    warning('archive_insert:NoEffectiveScale', ...
        ['campaign.effective_scale not found (rebuild the campaign with the ', ...
         'current build_campaign.m). Falling back to unnormalized distances.']);
    scale_vec = ones(1, numel(canonicalize_X(X_batch(1,:), campaign.data)));
end

for i = 1:n_cand
    arch.counts.total_submitted = arch.counts.total_submitted + 1;
    Xi = X_batch(i, :);

    % 1. Fast feasibility check if F_batch is provided
    if ~isempty(F_batch) && F_batch(i) >= arch.opts.feas_threshold
        arch.counts.rejected_infeasible = arch.counts.rejected_infeasible + 1;
        report.infeasible = report.infeasible + 1;
        continue;
    end

    % 2. Fast Canonical Hash Check BEFORE full Lambert/Kepler reconstruction
    [canon_vec, canon_hash, dec] = canonicalize_X(Xi, campaign.data);
    if isKey(arch.hash_map, canon_hash)
        arch.counts.rejected_duplicate = arch.counts.rejected_duplicate + 1;
        report.duplicates = report.duplicates + 1;
        continue;
    end

    % 3. Reconstruct Trajectory & Verify Consistency
    traj = reconstruct_trajectory(Xi, campaign, struct('verify_fitness', true));
    if ~traj.is_feasible || traj.total_dv >= arch.opts.feas_threshold
        arch.counts.rejected_infeasible = arch.counts.rejected_infeasible + 1;
        report.infeasible = report.infeasible + 1;
        continue;
    end
    if ~traj.consistency_ok
        arch.counts.rejected_consistency = arch.counts.rejected_consistency + 1;
        continue;
    end

    % 4. Verify Launch & Arrival Dates Lie Inside Campaign Windows
    tol_win = 1e-5;
    if dec.jdate_L < campaign.jdate_L_range(1) - tol_win || ...
       dec.jdate_L > campaign.jdate_L_range(2) + tol_win || ...
       dec.jdate_A < campaign.jdate_A_range(1) - tol_win || ...
       dec.jdate_A > campaign.jdate_A_range(2) + tol_win
        arch.counts.rejected_window = arch.counts.rejected_window + 1;
        continue;
    end

    % 5. Build Candidate Record
    rec = build_archive_record(traj, prov.campaign_id, prov.seed, gen_vec(i), arch.opts.code_version);
    c_key = rec.descriptors.cell_key;
    f_key = rec.descriptors.family_key;

    if isKey(arch.cell_map, c_key)
        cell_indices = arch.cell_map(c_key);
    else
        cell_indices = [];
    end

    if isKey(arch.family_map, f_key)
        fam_indices = arch.family_map(f_key);
    else
        fam_indices = [];
    end

    % 6. Check Near-Duplicate Distance Against Existing Members in the Cell
    %    (NOW NORMALIZED: divide each dimension by its campaign-specific
    %    physical span before computing the distance, so a trajectory
    %    that only differs in, say, swing-by geometry is not treated as
    %    "the same point" just because its date and TOF happen to match.)
    if ~isempty(cell_indices)
        % Records in the same descriptor cell_key can still have
        % different canon_vec lengths -- e.g. two phase-2 campaigns
        % (see run_two_phase_hgga.m) that converge to the same planet
        % sequence/DSM pattern but differ in how far their chromosome
        % was shrunk to the found swing-by count. Comparing against a
        % different-length vector is meaningless (and errors), so only
        % measure crowding against same-shaped existing records.
        same_len_mask = arrayfun(@(idx) numel(arch.records(idx).canon_vec) == numel(canon_vec), cell_indices);
        cmp_indices    = cell_indices(same_len_mask);
        if ~isempty(cmp_indices)
            existing_mat = vertcat(arch.records(cmp_indices).canon_vec);
            norm_diffs   = (existing_mat - canon_vec) ./ scale_vec;
            dists        = sqrt(mean(norm_diffs.^2, 2));
            if min(dists) < arch.opts.min_canon_dist
                arch.counts.rejected_crowded = arch.counts.rejected_crowded + 1;
                report.crowded = report.crowded + 1;
                continue;
            end
        end
    end

    % 7. Insert if Under Cap, Otherwise Run Diversity/Quality Replacement
    under_cell_cap = (numel(cell_indices) < arch.opts.max_per_cell);
    under_fam_cap  = (numel(fam_indices)  < arch.opts.max_per_family);

    if under_cell_cap && under_fam_cap
        new_idx = numel(arch.records) + 1;
        if isempty(arch.records)
            arch.records = rec;
        else
            arch.records(new_idx) = rec;
        end
        arch.hash_map(canon_hash) = new_idx;
        arch.cell_map(c_key)      = [cell_indices, new_idx];
        arch.family_map(f_key)    = [fam_indices, new_idx];

        arch.counts.inserted_new = arch.counts.inserted_new + 1;
        report.inserted          = report.inserted + 1;
    else
        % Cell or Family is at capacity: try replacing most crowded/worst member in cell
        if isempty(cell_indices)
            arch.counts.rejected_crowded = arch.counts.rejected_crowded + 1;
            report.crowded = report.crowded + 1;
            continue;
        end

        [do_replace, rep_slot_in_cell] = evaluate_cell_replacement( ...
            arch.records(cell_indices), rec, scale_vec);

        if do_replace
            target_idx = cell_indices(rep_slot_in_cell);
            old_hash   = arch.records(target_idx).canon_hash;
            if isKey(arch.hash_map, old_hash)
                remove(arch.hash_map, old_hash);
            end
            arch.records(target_idx)  = rec;
            arch.hash_map(canon_hash) = target_idx;

            arch.counts.replaced_existing = arch.counts.replaced_existing + 1;
            report.replaced               = report.replaced + 1;
        else
            arch.counts.rejected_crowded = arch.counts.rejected_crowded + 1;
            report.crowded = report.crowded + 1;
        end
    end
end
end

%% Helper: Register Campaign Entry
function arch = register_campaign_if_needed(arch, campaign, cid)
if isempty(arch.campaigns)
     existing_ids = [];
else
    existing_ids = [arch.campaigns.campaign_id];
end
if ~ismember(cid, existing_ids)
    c_entry = struct();
    c_entry.campaign_id   = cid;
    c_entry.name          = '';
    if isfield(campaign.config, 'name')
        c_entry.name = campaign.config.name;
    end
    c_entry.Home_planet   = campaign.data(1,1);
    c_entry.Target_planet = campaign.data(2,1);
    c_entry.swingby_max   = campaign.data(3,1);
    c_entry.MJD2000_L     = campaign.MJD2000_L;
    c_entry.MJD2000_A     = campaign.MJD2000_A;
    c_entry.N_dv          = campaign.N_dv;
    c_entry.ncdv          = campaign.ncdv;
    c_entry.nddv          = campaign.nddv;
    c_entry.mu            = campaign.mu;
    c_entry.revmax        = campaign.revmax;
    c_entry.hp_min        = campaign.data(10,1);
    c_entry.tof_max_const = campaign.tof_max_const;
    c_entry.LB            = campaign.LB(:)';
    c_entry.UB            = campaign.UB(:)';
    c_entry.data          = campaign.data;
    % NEW: carried through for QD-coverage accounting / future reuse
    if isfield(campaign, 'tof_tot_range')
        c_entry.tof_tot_range = campaign.tof_tot_range;
    else
        c_entry.tof_tot_range = [];
    end
    if isfield(campaign, 'effective_scale')
        c_entry.effective_scale = campaign.effective_scale;
    else
        c_entry.effective_scale = [];
    end
    if isempty(arch.campaigns)
        arch.campaigns = c_entry;
    else
        arch.campaigns(end+1) = c_entry;
    end
end
end

%% Helper: Package Single Archive Record
function rec = build_archive_record(traj, cid, seed, gen, code_ver)
dec  = traj.decoded;
desc = traj.descriptors;

rec = struct();
rec.campaign_id    = cid;
rec.seed           = seed;
rec.generation     = gen;
rec.code_version   = code_ver;
rec.canon_hash     = traj.canon_hash;
rec.raw_X          = dec.raw_X;
rec.effective_vec  = dec.effective_vec;
rec.effective_mask = dec.effective_mask;
rec.canon_vec      = traj.canon_vec;

% Labels & Breakdown
rec.total_dv       = traj.total_dv;
rec.dv_launch      = traj.dv_launch;
rec.dv_dsm_total   = traj.dv_dsm_total;
rec.dv_sby_total   = traj.dv_sby_total;
rec.dv_arrival     = traj.dv_arrival;

% Decoded variable blocks (padded for uniform table storage)
rec.Home_planet    = dec.Home_planet;
rec.Target_planet  = dec.Target_planet;
rec.swingby        = dec.swingby;
rec.N_legs         = dec.N_legs;
rec.dm             = dec.dm;
rec.MJD2000_L      = dec.MJD2000_L;
rec.MJD2000_A      = dec.MJD2000_A;
rec.tof_tot_days   = dec.TOF_tot_days;
rec.planet_padded  = dec.planet_padded;
rec.planet_mask    = dec.planet_mask;
rec.DSM_padded     = dec.DSM_padded;
rec.DSM_mask       = dec.DSM_mask;
rec.TOF_padded     = dec.TOF_padded;
rec.TOF_mask       = dec.TOF_mask;
rec.hp_padded      = dec.hp_padded;
rec.eta_padded     = dec.eta_padded;
rec.hp_eta_mask    = dec.hp_eta_mask;
rec.dsm_loc_padded = dec.dsm_loc_padded;
rec.dsm_loc_mask   = dec.dsm_loc_mask;
rec.Delta_v_padded = dec.Delta_v_padded;
rec.Delta_v_mask   = dec.Delta_v_mask;

% Emergent Lambert & Descriptors (desc now also carries macro_family_key,
% see compute_descriptors.m)
N_legs_max = numel(dec.DSM_padded);
revs_pad   = zeros(1, N_legs_max);
branch_pad = zeros(1, N_legs_max);
revs_pad(1:dec.N_legs)   = traj.lambert_revs;
branch_pad(1:dec.N_legs) = traj.lambert_branch;
rec.lambert_revs_padded   = revs_pad;
rec.lambert_branch_padded = branch_pad;
rec.descriptors           = desc;
end

%% Helper: Diversity + Quality Replacement Rule Within a Full Cell
function [do_replace, slot_idx] = evaluate_cell_replacement(cell_recs, cand_rec, scale_vec)
% scale_vec: 1 x D per-dimension physical-span normalizer, matching the
% canon_vec layout (see build_campaign.m / archive_insert.m). Every
% distance below is computed in normalized ("scale_vec units") space so
% that no single raw dimension (e.g. a date in MJD2000, ~O(1e3)) can
% dominate the comparison purely because of its native numeric range.
do_replace = false;
slot_idx   = 0;
K = numel(cell_recs);

dvs = [cell_recs.total_dv];
[~, best_i] = min(dvs);

% Case 1: New candidate is strictly lower delta-v than the cell's elite
% Replace the highest-delta-v member in the cell
if cand_rec.total_dv < dvs(best_i)
    [~, worst_i] = max(dvs);
    do_replace = true;
    slot_idx   = worst_i;
    return;
end

if K <= 1
    return;
end

% Case 2: Diversity replacement (protect cell elite best_i)
% Records sharing this cell_key can still have different canon_vec
% lengths (e.g. phase-2 campaigns in run_two_phase_hgga.m shrink their
% chromosome to the found swing-by count, so two campaigns converging on
% the same descriptor cell can disagree on padding width). vertcat'ing
% mixed-length rows errors immediately, and comparing across lengths is
% meaningless anyway, so restrict the diversity comparison to the subset
% of cell_recs whose canon_vec length matches the candidate's.
cand_len  = numel(cand_rec.canon_vec);
len_mask  = arrayfun(@(r) numel(r.canon_vec) == cand_len, cell_recs);
match_idx = find(len_mask);
if numel(match_idx) <= 1
    return; % nothing comparably-shaped in this cell to measure diversity against
end

sub_recs = cell_recs(match_idx);
mat      = vertcat(sub_recs.canon_vec);
mat_n    = mat ./ scale_vec;
cand_n   = cand_rec.canon_vec ./ scale_vec;

K2 = numel(sub_recs);
dist_mat = zeros(K2, K2);
for a = 1:K2
    for b = (a+1):K2
        d = norm(mat_n(a,:) - mat_n(b,:));
        dist_mat(a,b) = d;
        dist_mat(b,a) = d;
    end
    dist_mat(a,a) = Inf;
end

% Protect the lowest-dv member WITHIN this matched subset (best_i above
% was computed over the full, possibly mixed-length, cell and may not
% even be a member of match_idx).
dvs_sub = [sub_recs.total_dv];
[~, best_i_sub] = min(dvs_sub);

nn_dists = min(dist_mat, [], 2);
nn_dists(best_i_sub) = Inf;
[min_nn_old, crowded_i] = min(nn_dists);

% Check if swapping crowded_i with cand_rec increases minimum pairwise distance
survivors  = mat_n([1:crowded_i-1, crowded_i+1:K2], :);
cand_dists = sqrt(sum((survivors - cand_n).^2, 2));
if min(cand_dists) > min_nn_old
    do_replace = true;
    slot_idx   = match_idx(crowded_i); % map back to this record's index within the full cell_recs
end
end