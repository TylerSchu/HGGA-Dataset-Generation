function desc = compute_descriptors(X_or_dec_or_traj, campaign_or_data, bin_opts)
% COMPUTE_DESCRIPTORS Computes trajectory family and quality-diversity cell
% descriptors from a raw chromosome X, a decode_X struct, or a
% reconstruct_trajectory struct.
%
% Inputs:
%   X_or_dec_or_traj - Raw X, decoded struct (from decode_X), or traj struct
%                      (from reconstruct_trajectory)
%   campaign_or_data - (Optional) campaign struct or 30 x N_legs_max data matrix
%   bin_opts         - (Optional) struct:
%                        .num_launch_bins (default: 10)
%                        .launch_bin_days (default: 30, used if no campaign window)
%                        .tof_bin_days    (default: 50)
%
% CHANGELOG (this revision):
%   - Added desc.macro_family_key: a coarser grouping key built ONLY from
%     the planet sequence and flight direction. The previous family_key
%     also folded in the per-leg DSM count pattern and the emergent
%     Lambert revolution/branch choice -- both of which are largely
%     incidental outcomes of the solver rather than a deliberately
%     explored design axis, and were inflating the reported number of
%     "distinct families" (e.g. one Earth-Venus-Mars gravity-assist
%     strategy was being counted as 3-4 separate families purely
%     because of which leg happened to carry a DSM). Report diversity
%     at BOTH resolutions: family_key (fine) and macro_family_key
%     (coarse, planet-sequence level).

if nargin < 2, campaign_or_data = []; end
if nargin < 3 || isempty(bin_opts), bin_opts = struct(); end
if ~isfield(bin_opts, 'num_launch_bins'), bin_opts.num_launch_bins = 10; end
if ~isfield(bin_opts, 'launch_bin_days'), bin_opts.launch_bin_days = 30; end
if ~isfield(bin_opts, 'tof_bin_days'),    bin_opts.tof_bin_days    = 50; end

% 1. Unpack Input (traj struct vs. decode_X struct vs. raw X)
has_lambert = false;
lambert_revs   = [];
lambert_branch = [];

if isstruct(X_or_dec_or_traj) && isfield(X_or_dec_or_traj, 'decoded')
    traj = X_or_dec_or_traj;
    dec  = traj.decoded;
    if isfield(traj, 'lambert_revs') && ~isempty(traj.lambert_revs)
        has_lambert    = true;
        lambert_revs   = traj.lambert_revs;
        lambert_branch = traj.lambert_branch;
    end
elseif isstruct(X_or_dec_or_traj) && isfield(X_or_dec_or_traj, 'planet_m')
    dec = X_or_dec_or_traj;
else
    if isstruct(campaign_or_data) && isfield(campaign_or_data, 'data')
        dec = decode_X(X_or_dec_or_traj, campaign_or_data.data);
    else
        dec = decode_X(X_or_dec_or_traj, campaign_or_data);
    end
end

% 2. Sequence Descriptor (e.g., [3 2 4] -> '3-2-4', seq_id = 324)
seq_vec  = dec.planet_m;
seq_str  = strjoin(arrayfun(@num2str, seq_vec, 'UniformOutput', false), '-');
seq_id   = polyval(seq_vec, 10); % Base-10 integer encoding for planets 1..9

% 3. DSM Pattern Descriptor (active legs only, e.g., [1 0] -> '1-0')
dsm_vec  = dec.DSM;
dsm_str  = strjoin(arrayfun(@num2str, dsm_vec, 'UniformOutput', false), '-');
dsm_id   = polyval(dsm_vec + 1, 10); % Shift by +1 so leading 0s are preserved

% 4. Total Flight Time & Launch-Date Bin
tof_tot_days = dec.TOF_tot_days;
tof_bin      = floor(tof_tot_days / bin_opts.tof_bin_days);

if isstruct(campaign_or_data) && isfield(campaign_or_data, 'MJD2000_L')
    L_range = campaign_or_data.MJD2000_L;
    span = L_range(2) - L_range(1);
    if span > 0
        rel_pos    = (dec.MJD2000_L - L_range(1)) / span;
        launch_bin = min(bin_opts.num_launch_bins - 1, ...
                         max(0, floor(rel_pos * bin_opts.num_launch_bins)));
    else
        launch_bin = 0; % Fixed launch date
    end
else
    launch_bin = floor(dec.MJD2000_L / bin_opts.launch_bin_days);
end

% 5. Emergent Lambert Revolutions & Branch Descriptors
if has_lambert
    rev_str    = strjoin(arrayfun(@num2str, lambert_revs, 'UniformOutput', false), '-');
    branch_str = strjoin(arrayfun(@num2str, lambert_branch, 'UniformOutput', false), '-');
else
    rev_str    = 'uncomputed';
    branch_str = 'uncomputed';
end

% 6. Composite Keys for Archive Bucketing

% 6a. Macro-family key (NEW): planet sequence + flight direction ONLY.
%     This is the "which gravity-assist strategy" grouping and is what
%     should be reported when the question is "how many genuinely
%     distinct mission strategies did we find," as opposed to "how many
%     fine-grained design variants."
macro_family_key = sprintf('S:%s|dm:%d', seq_str, dec.dm);

% 6b. Fine-grained family key (unchanged): adds the DSM count pattern,
%     direction, and emergent Lambert revolution structure.
if has_lambert
    family_key = sprintf('S:%s|D:%s|dm:%d|R:%s', seq_str, dsm_str, dec.dm, rev_str);
else
    family_key = sprintf('S:%s|D:%s|dm:%d', seq_str, dsm_str, dec.dm);
end

% 6c. Full Quality-Diversity (QD) cell key: adds launch window bin and TOF bin
cell_key = sprintf('%s|L:%d|T:%d', family_key, launch_bin, tof_bin);

% 7. Package Output Struct
desc = struct();
desc.swingby          = dec.swingby;
desc.N_legs           = dec.N_legs;
desc.dm               = dec.dm;
desc.planet_m         = seq_vec;
desc.seq_str          = seq_str;
desc.seq_id           = seq_id;
desc.DSM              = dsm_vec;
desc.total_dsms       = sum(dsm_vec);
desc.dsm_str          = dsm_str;
desc.dsm_id           = dsm_id;
desc.MJD2000_L        = dec.MJD2000_L;
desc.MJD2000_A        = dec.MJD2000_A;
desc.tof_tot_days     = tof_tot_days;
desc.launch_bin       = launch_bin;
desc.tof_bin          = tof_bin;
desc.has_lambert      = has_lambert;
desc.lambert_revs     = lambert_revs;
desc.lambert_branch   = lambert_branch;
desc.rev_str          = rev_str;
desc.branch_str       = branch_str;
desc.macro_family_key = macro_family_key;
desc.family_key       = family_key;
desc.cell_key         = cell_key;
end