function stats = archive_stats(arch, print_summary, bin_opts)
% ARCHIVE_STATS Computes quality-diversity metrics, Vendi score, range
% coverage, family/macro-family evenness, QD-cell coverage, and gap
% reports for the trajectory archive.
%
% Inputs:
%   arch          - Archive struct (from archive_init / archive_insert)
%   print_summary - (Optional, default true) print a text report
%   bin_opts      - (Optional) struct with the SAME fields used when the
%                   archive's trajectories were descriptor-tagged by
%                   compute_descriptors.m:
%                     .num_launch_bins (default: 10)
%                     .tof_bin_days    (default: 50)
%                   This MUST match what was actually used at insertion
%                   time for the coverage denominator to be meaningful;
%                   the archive does not currently persist bin_opts
%                   itself, so these are re-supplied here as the best
%                   available approximation of what compute_descriptors
%                   used (its own defaults, unless you've changed them).
%
% CHANGELOG (this revision):
%   - Added family-evenness reporting (Shannon H, Pielou J) at BOTH the
%     fine-grained family_key level (existing behavior, but previously
%     not actually computed by this function) and the new coarser
%     macro_family_key level (planet sequence + direction only). The
%     fine-grained count folds in incidental DSM-pattern and emergent
%     Lambert-revolution variation, which inflates the apparent number
%     of "distinct families" relative to the number of genuinely
%     distinct mission strategies found; the macro-level number is the
%     more honest answer to "how many different strategies did we find."
%   - Added QD-cell coverage: for each campaign, the fraction of
%     (launch_bin x tof_bin) cells that are actually occupied versus the
%     total number of cells that could in principle be reached given
%     that campaign's launch/arrival windows. This directly answers the
%     "coverage gaps" requirement -- Pielou evenness alone says nothing
%     about whether large regions of the explored launch/TOF space are
%     simply empty.

if nargin < 2, print_summary = true; end
if nargin < 3 || isempty(bin_opts), bin_opts = struct(); end
if ~isfield(bin_opts, 'num_launch_bins'), bin_opts.num_launch_bins = 10; end
if ~isfield(bin_opts, 'tof_bin_days'),    bin_opts.tof_bin_days    = 50; end

N = numel(arch.records);
stats = struct();
stats.num_archived   = N;
stats.num_campaigns  = numel(arch.campaigns);
stats.counts         = arch.counts;

if N == 0
    stats.num_cells      = 0;
    stats.num_families   = 0;
    stats.vendi_score    = 0;
    stats.range_coverage = 0;
    if print_summary
        fprintf('Archive is currently empty (0 records).\n');
    end
    return;
end

% 1. Cell and Family Occupancy Distribution
cell_keys = keys(arch.cell_map);
fam_keys  = keys(arch.family_map);
stats.num_cells    = numel(cell_keys);
stats.num_families = numel(fam_keys);

cell_counts = zeros(1, stats.num_cells);
for k = 1:stats.num_cells
    cell_counts(k) = numel(arch.cell_map(cell_keys{k}));
end

fam_counts = zeros(1, stats.num_families);
for k = 1:stats.num_families
    fam_counts(k) = numel(arch.family_map(fam_keys{k}));
end

[sorted_fam_counts, fam_order] = sort(fam_counts, 'descend');
sorted_fam_keys = fam_keys(fam_order);

stats.cell_occupancy_mean = mean(cell_counts);
stats.cell_occupancy_max  = max(cell_counts);
stats.underexplored_cells = cell_keys(cell_counts == 1);
stats.top_families        = table(sorted_fam_keys(:), sorted_fam_counts(:), ...
    'VariableNames', {'FamilyKey', 'Count'});

% 1b. Fine-grained family evenness (Shannon entropy / Pielou evenness)
p_fine = fam_counts / sum(fam_counts);
H_fine = -sum(p_fine .* log(p_fine));
S_fine = stats.num_families;
Hmax_fine = log(max(1, S_fine));
pielou_fine = H_fine / max(eps, Hmax_fine);

stats.fine_family_entropy  = H_fine;
stats.fine_family_count    = S_fine;
stats.fine_family_pielou   = pielou_fine;

% 1c. Macro-family evenness (NEW): group by planet sequence + direction
% only, ignoring incidental DSM-pattern / Lambert-revolution variants.
macro_keys_all = cell(1, N);
for i = 1:N
    if isfield(arch.records(i).descriptors, 'macro_family_key')
        macro_keys_all{i} = arch.records(i).descriptors.macro_family_key;
    else
        % Archive predates the macro_family_key addition: fall back to
        % the fine-grained key (macro stats will then equal fine stats
        % for those records -- a visible signal that descriptors need
        % to be recomputed with the updated compute_descriptors.m).
        macro_keys_all{i} = arch.records(i).descriptors.family_key;
    end
end
[uniq_macro, ~, ic] = unique(macro_keys_all);
macro_counts = accumarray(ic(:), 1);
S_macro = numel(uniq_macro);
p_macro = macro_counts / N;
H_macro = -sum(p_macro .* log(p_macro));
Hmax_macro = log(max(1, S_macro));
pielou_macro = H_macro / max(eps, Hmax_macro);

[sorted_macro_counts, macro_order] = sort(macro_counts, 'descend');
sorted_macro_keys = uniq_macro(macro_order);

stats.macro_family_entropy = H_macro;
stats.macro_family_count   = S_macro;
stats.macro_family_pielou  = pielou_macro;
stats.top_macro_families   = table(sorted_macro_keys(:), sorted_macro_counts(:), ...
    'VariableNames', {'MacroFamilyKey', 'Count'});

% 2. Delta-v & TOF Summary Statistics
dvs  = [arch.records.total_dv];
tofs = [arch.records.tof_tot_days];
stats.dv_min    = min(dvs);
stats.dv_median = median(dvs);
stats.dv_mean   = mean(dvs);
stats.dv_max    = max(dvs);
stats.tof_range = [min(tofs), max(tofs)];

% 3. Range Coverage & Vendi Score on Standardized Effective Vectors
% Group by vector length (in case multiple campaigns have different N_legs_max)
vec_lengths = arrayfun(@(r) numel(r.canon_vec), arch.records);
unique_lens = unique(vec_lengths);

vendi_per_group = zeros(1, numel(unique_lens));
range_cov_group = zeros(1, numel(unique_lens));
group_weights   = zeros(1, numel(unique_lens));

for g = 1:numel(unique_lens)
    L_g = unique_lens(g);
    idx_g = find(vec_lengths == L_g);
    n_g   = numel(idx_g);
    group_weights(g) = n_g;

    mat_g  = vertcat(arch.records(idx_g).canon_vec);
    mask_g = vertcat(arch.records(idx_g).effective_mask);

    % Range coverage across active continuous dimensions
    active_cols = find(any(mask_g > 0, 1));
    if n_g > 1 && ~isempty(active_cols)
        col_min = min(mat_g(:, active_cols), [], 1);
        col_max = max(mat_g(:, active_cols), [], 1);
        active_span = col_max - col_min;
        non_const = active_span > 1e-8;
        if any(non_const)
            % Normalized IQR/span coverage proxy in [0, 1]
            q75 = prctile(mat_g(:, active_cols(non_const)), 75, 1);
            q25 = prctile(mat_g(:, active_cols(non_const)), 25, 1);
            range_cov_group(g) = mean(min(1, (q75 - q25) ./ (0.5 * active_span(non_const))));
        end
    end

    % Vendi Score using RBF kernel on z-scored features
    if n_g == 1
        vendi_per_group(g) = 1.0;
    else
        % Cap subsample at 1000 for fast eigendecomposition
        if n_g > 1000
            sub_idx = round(linspace(1, n_g, 1000));
            X_sub = mat_g(sub_idx, :);
        else
            X_sub = mat_g;
        end
        n_sub = size(X_sub, 1);
        mu_col  = mean(X_sub, 1);
        std_col = std(X_sub, 0, 1);
        std_col(std_col < 1e-8) = 1;
        Z = (X_sub - mu_col) ./ std_col;

        % Pairwise squared Euclidean distance
        sq_norms = sum(Z.^2, 2);
        D2 = max(0, sq_norms + sq_norms' - 2 * (Z * Z'));
        med_d2 = median(D2(D2 > 0));
        if isempty(med_d2) || med_d2 <= 0
            med_d2 = size(Z, 2);
        end
        K_mat = exp(-D2 / (2 * med_d2)) / n_sub;
        eigvals = real(eig((K_mat + K_mat') / 2));
        eigvals = eigvals(eigvals > 1e-12);
        eigvals = eigvals / sum(eigvals);
        vendi_per_group(g) = exp(-sum(eigvals .* log(eigvals)));
    end
end

stats.vendi_score    = sum(vendi_per_group);
stats.range_coverage = sum(range_cov_group .* group_weights) / max(1, sum(group_weights));

% 4. QD-Cell Coverage per Campaign (NEW)
% For each campaign, compare the number of DISTINCT (launch_bin, tof_bin)
% pairs actually occupied against the total number of such bins that are
% theoretically reachable given that campaign's launch/arrival windows
% and bin_opts. A low fraction here is a direct, literal measurement of
% "coverage gaps" -- e.g. the Mercury campaign's QD heatmap being almost
% entirely empty outside a narrow band will show up as a low percentage
% here, rather than being invisible to a family-evenness number alone.
camp_names   = {};
camp_occ     = [];
camp_total   = [];
camp_cov     = [];

for c = 1:numel(arch.campaigns)
    cid = arch.campaigns(c).campaign_id;
    idx_c = find([arch.records.campaign_id] == cid);
    if isempty(idx_c)
        continue;
    end

    lb = zeros(1, numel(idx_c));
    tb = zeros(1, numel(idx_c));
    for k = 1:numel(idx_c)
        lb(k) = arch.records(idx_c(k)).descriptors.launch_bin;
        tb(k) = arch.records(idx_c(k)).descriptors.tof_bin;
    end
    occ_cells = size(unique([lb(:), tb(:)], 'rows'), 1);

    if isfield(arch.campaigns(c), 'tof_tot_range') && ~isempty(arch.campaigns(c).tof_tot_range)
        tr = arch.campaigns(c).tof_tot_range;
        n_tof_bins = floor(max(tr) / bin_opts.tof_bin_days) ...
                   - floor(min(tr) / bin_opts.tof_bin_days) + 1;
    else
        % Fall back to the observed TOF-bin range (underestimates total
        % reachable bins, so coverage % will read optimistically high).
        n_tof_bins = max(tb) - min(tb) + 1;
    end
    n_tof_bins = max(1, n_tof_bins);
    total_cells = bin_opts.num_launch_bins * n_tof_bins;

    nm = arch.campaigns(c).name;
    if isempty(nm)
        nm = sprintf('campaign_%d', cid);
    end
    camp_names{end+1}  = nm; %#ok<AGROW>
    camp_occ(end+1)    = occ_cells; %#ok<AGROW>
    camp_total(end+1)  = total_cells; %#ok<AGROW>
    camp_cov(end+1)    = occ_cells / total_cells; %#ok<AGROW>
end

stats.qd_coverage_table = table(camp_names(:), camp_occ(:), camp_total(:), camp_cov(:), ...
    'VariableNames', {'Campaign', 'OccupiedCells', 'TotalReachableCells', 'CoverageFraction'});
if ~isempty(camp_cov)
    stats.qd_coverage_mean = mean(camp_cov);
else
    stats.qd_coverage_mean = NaN;
end

% 5. Print Diagnostic Summary & Gap Report
if print_summary
    fprintf('=== Archive Summary & Gap Report ===\n');
    fprintf('  Archived Unique Trajectories : %d (across %d campaigns)\n', N, stats.num_campaigns);
    fprintf('  Submitted Feasible Candidates: %d (Duplicates skipped: %d, Crowded: %d)\n', ...
        arch.counts.total_submitted - arch.counts.rejected_infeasible, ...
        arch.counts.rejected_duplicate, arch.counts.rejected_crowded);

    fprintf('\n  --- Fine-grained families (sequence + DSM pattern + Lambert revs) ---\n');
    fprintf('  Families (S)                 : %d\n', stats.fine_family_count);
    fprintf('  Shannon entropy (H)          : %.3f (max possible = %.3f)\n', H_fine, Hmax_fine);
    fprintf('  Pielou evenness (H/Hmax)     : %.3f\n', pielou_fine);

    fprintf('\n  --- Macro families (planet sequence + direction only) ---\n');
    fprintf('  Macro families (S)           : %d\n', stats.macro_family_count);
    fprintf('  Shannon entropy (H)          : %.3f (max possible = %.3f)\n', H_macro, Hmax_macro);
    fprintf('  Pielou evenness (H/Hmax)     : %.3f\n', pielou_macro);
    fprintf('  Top 5 macro families:\n');
    n_show_m = min(5, height(stats.top_macro_families));
    for r = 1:n_show_m
        fprintf('    %d. %-40s : %d trajectories\n', ...
            r, stats.top_macro_families.MacroFamilyKey{r}, stats.top_macro_families.Count(r));
    end
    if stats.macro_family_pielou < stats.fine_family_pielou - 0.05
        fprintf(['  NOTE: macro-level evenness is notably lower than fine-grained evenness.\n', ...
                 '        A meaningful share of the fine-grained "diversity" is incidental\n', ...
                 '        DSM-pattern / Lambert-revolution variation on a smaller set of\n', ...
                 '        underlying gravity-assist strategies, not independently explored.\n']);
    end

    fprintf('\n  --- QD-cell coverage (launch bin x TOF bin), per campaign ---\n');
    fprintf('  (bin_opts: num_launch_bins=%d, tof_bin_days=%d -- must match insertion-time settings)\n', ...
        bin_opts.num_launch_bins, bin_opts.tof_bin_days);
    for r = 1:height(stats.qd_coverage_table)
        fprintf('    %-24s : %4d / %4d cells occupied (%.1f%%)\n', ...
            stats.qd_coverage_table.Campaign{r}, ...
            stats.qd_coverage_table.OccupiedCells(r), ...
            stats.qd_coverage_table.TotalReachableCells(r), ...
            100 * stats.qd_coverage_table.CoverageFraction(r));
    end
    if ~isnan(stats.qd_coverage_mean)
        fprintf('  Mean coverage across campaigns: %.1f%%\n', 100 * stats.qd_coverage_mean);
    end

    fprintf('\n  Occupied QD Cells            : %d (Mean %.2f/cell, Max %d/cell)\n', ...
        stats.num_cells, stats.cell_occupancy_mean, stats.cell_occupancy_max);
    fprintf('  Underexplored Cells (n == 1) : %d (%.1f%% of cells)\n', ...
        numel(stats.underexplored_cells), 100 * numel(stats.underexplored_cells) / max(1, stats.num_cells));
    fprintf('  Delta-v Range (km/s)         : Min = %.3f | Median = %.3f | Max = %.3f\n', ...
        stats.dv_min, stats.dv_median, stats.dv_max);
    fprintf('  Vendi Score (Effective N)    : %.2f\n', stats.vendi_score);
end
end