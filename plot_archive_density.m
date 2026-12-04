function plot_archive_density(arch)
% PLOT_ARCHIVE_DENSITY Visualizes how evenly archived trajectories are
% distributed across structural families and QD cells.
%
% Produces three figures:
%   1. Rank-abundance (Whittaker) plot of family occupancy, plus Pielou's
%      evenness index printed to the console.
%   2. Per-target-planet heatmap of QD cell occupancy (launch_bin x tof_bin).
%   3. 2D PCA scatter of canon_vec, colored by family, as an overall map
%      of where the archive sits (and doesn't sit) in design space.
%
% Input:
%   arch - Archive struct from archive_init/archive_insert

if numel(arch.records) == 0
    fprintf('Archive is empty; nothing to plot.\n');
    return;
end

%% 1. Rank-abundance plot of family occupancy
fam_keys   = keys(arch.family_map);
fam_counts = cellfun(@(k) numel(arch.family_map(k)), fam_keys);
[sorted_counts, order] = sort(fam_counts, 'descend');
sorted_keys = fam_keys(order);

N = sum(sorted_counts);
S = numel(sorted_counts);
p = sorted_counts / N;
H = -sum(p .* log(p));                 % Shannon entropy over families
evenness = H / log(S);                 % Pielou's evenness, in [0, 1]

figure('Name', 'Family rank-abundance');
bar(sorted_counts, 'FaceColor', [0.2 0.4 0.7]);
set(gca, 'YScale', 'log');
xlabel('Family rank');
ylabel('# trajectories (log scale)');
title(sprintf('Rank-abundance across %d families (Pielou evenness = %.3f)', S, evenness));
grid on;

fprintf('=== Family Evenness ===\n');
fprintf('  Families (S)          : %d\n', S);
fprintf('  Total trajectories (N): %d\n', N);
fprintf('  Shannon entropy (H)   : %.3f (max possible = %.3f)\n', H, log(S));
fprintf('  Pielou evenness (H/Hmax): %.3f  (1.0 = perfectly even, 0 = one family dominates)\n', evenness);
fprintf('  Top 5 families:\n');
for i = 1:min(5, S)
    fprintf('    %d. %-40s : %d\n', i, sorted_keys{i}, sorted_counts(i));
end

%% 2. Per-target-planet QD cell heatmaps (launch_bin x tof_bin)
targets = unique([arch.records.Target_planet]);
planet_names = {'Mercury','Venus','Earth','Mars','Jupiter','Saturn','Uranus','Neptune'};

figure('Name', 'QD cell occupancy by target planet');
n_t = numel(targets);
n_cols = ceil(sqrt(n_t));
n_rows = ceil(n_t / n_cols);

for ti = 1:n_t
    t = targets(ti);
    idx_t = find([arch.records.Target_planet] == t);
    lb = arrayfun(@(r) r.descriptors.launch_bin, arch.records(idx_t));
    tb = arrayfun(@(r) r.descriptors.tof_bin, arch.records(idx_t));

    max_lb = max(lb); max_tb = max(tb);
    M = zeros(max_tb + 1, max_lb + 1);
    for i = 1:numel(idx_t)
        M(tb(i)+1, lb(i)+1) = M(tb(i)+1, lb(i)+1) + 1;
    end

    subplot(n_rows, n_cols, ti);
    imagesc(M);
    axis xy;
    colorbar;
    colormap(gca, 'parula');
    xlabel('Launch bin');
    ylabel('TOF bin');
    if t >= 1 && t <= numel(planet_names)
        title(sprintf('%s (n=%d)', planet_names{t}, numel(idx_t)));
    else
        title(sprintf('Planet %d (n=%d)', t, numel(idx_t)));
    end
end
sgtitle('QD cell density: launch window bin x time-of-flight bin');

%% 3. 2D PCA map of the archive, colored by family
% canon_vec length varies across records whose campaigns have different
% swingby_max (hence different N_legs_max), so group by length first,
% exactly as archive_stats.m does, and give each group its own subplot.
vec_lengths = arrayfun(@(r) numel(r.canon_vec), arch.records);
unique_lens = unique(vec_lengths);

fam_strs_all = arrayfun(@(r) r.descriptors.family_key, arch.records, 'UniformOutput', false);
[~, ~, fam_id_all] = unique(fam_strs_all);   % family ids shared across groups for consistent coloring

figure('Name', 'PCA map of archive, colored by family');
n_g = numel(unique_lens);
n_cols = ceil(sqrt(n_g));
n_rows = ceil(n_g / n_cols);

for g = 1:n_g
    L_g = unique_lens(g);
    idx_g = find(vec_lengths == L_g);
    n_g_rec = numel(idx_g);

    subplot(n_rows, n_cols, g);
    if n_g_rec < 3
        text(0.5, 0.5, sprintf('Group len=%d\n(only %d records,\ntoo few for PCA)', L_g, n_g_rec), ...
            'HorizontalAlignment', 'center');
        axis off;
        continue;
    end

    mat_g = vertcat(arch.records(idx_g).canon_vec);
    mu_col  = mean(mat_g, 1);
    std_col = std(mat_g, 0, 1);
    std_col(std_col < 1e-8) = 1;
    Z_g = (mat_g - mu_col) ./ std_col;

    [~, score_g] = pca(Z_g);
    if size(score_g, 2) < 2
        text(0.5, 0.5, sprintf('Group len=%d\n(not enough variance\nfor 2D PCA)', L_g), ...
            'HorizontalAlignment', 'center');
        axis off;
        continue;
    end

    scatter(score_g(:,1), score_g(:,2), 25, fam_id_all(idx_g), 'filled');
    colormap(gca, 'turbo');
    xlabel('PC1'); ylabel('PC2');
    title(sprintf('Design-vector length %d (n=%d)', L_g, n_g_rec));
    grid on;
end
sgtitle('Archive design-space map per chromosome length (color = family, consistent across panels)');

end
