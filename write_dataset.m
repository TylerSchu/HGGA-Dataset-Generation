function out_info = write_dataset(arch, h5_filepath, dict_filepath)
% WRITE_DATASET Writes the validated MGADSM trajectory archive to an HDF5
% file (/campaigns and /trajectories groups) and exports a JSON data dictionary.
%
% Inputs:
%   arch          - Archive struct populated by archive_insert
%   h5_filepath   - Path to output .h5 file (default: 'mgadsm_dataset.h5')
%   dict_filepath - Path to output data dictionary (default: '<h5_base>_dictionary.json')

if nargin < 2 || isempty(h5_filepath)
    h5_filepath = 'mgadsm_dataset.h5';
end
if nargin < 3 || isempty(dict_filepath)
    [p, f, ~] = fileparts(h5_filepath);
    if isempty(p)
        dict_filepath = [f, '_dictionary.json'];
    else
        dict_filepath = fullfile(p, [f, '_dictionary.json']);
    end
end

N = numel(arch.records);
C = numel(arch.campaigns);
if N == 0
    error('write_dataset:EmptyArchive', 'Cannot write HDF5 dataset: archive has 0 records.');
end

if exist(h5_filepath, 'file') == 2
    delete(h5_filepath);
end

% 1. Write /campaigns Group
camp_ids     = [arch.campaigns.campaign_id]';
camp_home    = [arch.campaigns.Home_planet]';
camp_target  = [arch.campaigns.Target_planet]';
camp_sbymax  = [arch.campaigns.swingby_max]';
camp_N_dv    = [arch.campaigns.N_dv]';
camp_mu      = [arch.campaigns.mu]';
camp_revmax  = [arch.campaigns.revmax]';
camp_hpmin   = [arch.campaigns.hp_min]';
camp_tofmax  = [arch.campaigns.tof_max_const]';
camp_mjd_L   = vertcat(arch.campaigns.MJD2000_L);
camp_mjd_A   = vertcat(arch.campaigns.MJD2000_A);

write_h5_numeric(h5_filepath, '/campaigns/campaign_id',   camp_ids);
write_h5_numeric(h5_filepath, '/campaigns/Home_planet',   camp_home);
write_h5_numeric(h5_filepath, '/campaigns/Target_planet', camp_target);
write_h5_numeric(h5_filepath, '/campaigns/swingby_max',   camp_sbymax);
write_h5_numeric(h5_filepath, '/campaigns/N_dv',          camp_N_dv);
write_h5_numeric(h5_filepath, '/campaigns/mu',            camp_mu);
write_h5_numeric(h5_filepath, '/campaigns/revmax',        camp_revmax);
write_h5_numeric(h5_filepath, '/campaigns/hp_min',        camp_hpmin);
write_h5_numeric(h5_filepath, '/campaigns/tof_max_const', camp_tofmax);
write_h5_numeric(h5_filepath, '/campaigns/MJD2000_L_win', camp_mjd_L);
write_h5_numeric(h5_filepath, '/campaigns/MJD2000_A_win', camp_mjd_A);

% Pad 30 x N_legs_max data matrices across campaigns into 30 x max_cols x C
max_data_cols = max(arrayfun(@(c) size(c.data, 2), arch.campaigns));
data_tensor   = zeros(30, max_data_cols, C);
for c = 1:C
    cols = size(arch.campaigns(c).data, 2);
    data_tensor(:, 1:cols, c) = arch.campaigns(c).data;
end
write_h5_numeric(h5_filepath, '/campaigns/data_matrix', data_tensor);

% 2. Write /trajectories Scalars & Provenance
write_h5_numeric(h5_filepath, '/trajectories/campaign_id',   [arch.records.campaign_id]');
write_h5_numeric(h5_filepath, '/trajectories/seed',          [arch.records.seed]');
write_h5_numeric(h5_filepath, '/trajectories/generation',    [arch.records.generation]');
write_h5_numeric(h5_filepath, '/trajectories/Home_planet',   [arch.records.Home_planet]');
write_h5_numeric(h5_filepath, '/trajectories/Target_planet', [arch.records.Target_planet]');
write_h5_numeric(h5_filepath, '/trajectories/swingby',       [arch.records.swingby]');
write_h5_numeric(h5_filepath, '/trajectories/N_legs',        [arch.records.N_legs]');
write_h5_numeric(h5_filepath, '/trajectories/dm',            [arch.records.dm]');
write_h5_numeric(h5_filepath, '/trajectories/MJD2000_L',     [arch.records.MJD2000_L]');
write_h5_numeric(h5_filepath, '/trajectories/MJD2000_A',     [arch.records.MJD2000_A]');
write_h5_numeric(h5_filepath, '/trajectories/tof_tot_days',  [arch.records.tof_tot_days]');

% Delta-v Labels
write_h5_numeric(h5_filepath, '/trajectories/total_dv',      [arch.records.total_dv]');
write_h5_numeric(h5_filepath, '/trajectories/dv_launch',     [arch.records.dv_launch]');
write_h5_numeric(h5_filepath, '/trajectories/dv_dsm_total',  [arch.records.dv_dsm_total]');
write_h5_numeric(h5_filepath, '/trajectories/dv_sby_total',  [arch.records.dv_sby_total]');
write_h5_numeric(h5_filepath, '/trajectories/dv_arrival',    [arch.records.dv_arrival]');

% Descriptor Labels
descs = [arch.records.descriptors];
write_h5_numeric(h5_filepath, '/trajectories/seq_id',        [descs.seq_id]');
write_h5_numeric(h5_filepath, '/trajectories/dsm_id',        [descs.dsm_id]');
write_h5_numeric(h5_filepath, '/trajectories/total_dsms',    [descs.total_dsms]');
write_h5_numeric(h5_filepath, '/trajectories/launch_bin',    [descs.launch_bin]');
write_h5_numeric(h5_filepath, '/trajectories/tof_bin',       [descs.tof_bin]');

% 3. Write /trajectories Padded Design Matrices & Masks
write_h5_numeric(h5_filepath, '/trajectories/raw_X',          stack_padded_rows(arch.records, 'raw_X', NaN));
write_h5_numeric(h5_filepath, '/trajectories/effective_vec',  stack_padded_rows(arch.records, 'effective_vec', 0));
write_h5_numeric(h5_filepath, '/trajectories/effective_mask', stack_padded_rows(arch.records, 'effective_mask', 0));
write_h5_numeric(h5_filepath, '/trajectories/canon_vec',      stack_padded_rows(arch.records, 'canon_vec', 0));

write_h5_numeric(h5_filepath, '/trajectories/planet_padded',  stack_padded_rows(arch.records, 'planet_padded', 0));
write_h5_numeric(h5_filepath, '/trajectories/planet_mask',    stack_padded_rows(arch.records, 'planet_mask', 0));
write_h5_numeric(h5_filepath, '/trajectories/DSM_padded',     stack_padded_rows(arch.records, 'DSM_padded', 0));
write_h5_numeric(h5_filepath, '/trajectories/DSM_mask',       stack_padded_rows(arch.records, 'DSM_mask', 0));
write_h5_numeric(h5_filepath, '/trajectories/TOF_padded',     stack_padded_rows(arch.records, 'TOF_padded', 0));
write_h5_numeric(h5_filepath, '/trajectories/TOF_mask',       stack_padded_rows(arch.records, 'TOF_mask', 0));
write_h5_numeric(h5_filepath, '/trajectories/hp_padded',      stack_padded_rows(arch.records, 'hp_padded', 0));
write_h5_numeric(h5_filepath, '/trajectories/eta_padded',     stack_padded_rows(arch.records, 'eta_padded', 0));
write_h5_numeric(h5_filepath, '/trajectories/hp_eta_mask',    stack_padded_rows(arch.records, 'hp_eta_mask', 0));
write_h5_numeric(h5_filepath, '/trajectories/dsm_loc_padded', stack_padded_rows(arch.records, 'dsm_loc_padded', 0));
write_h5_numeric(h5_filepath, '/trajectories/dsm_loc_mask',   stack_padded_rows(arch.records, 'dsm_loc_mask', 0));
write_h5_numeric(h5_filepath, '/trajectories/lambert_revs_padded',   stack_padded_rows(arch.records, 'lambert_revs_padded', 0));
write_h5_numeric(h5_filepath, '/trajectories/lambert_branch_padded', stack_padded_rows(arch.records, 'lambert_branch_padded', 0));

% Flatten Delta_v_padded (n_imp_slots x 3) per row into N x (3*max_imp_slots)
dv_flat_cells = cell(N, 1);
dv_mask_cells = cell(N, 1);
for i = 1:N
    dv_flat_cells{i} = reshape(arch.records(i).Delta_v_padded', 1, []);
    dv_mask_cells{i} = reshape(arch.records(i).Delta_v_mask',   1, []);
end
write_h5_numeric(h5_filepath, '/trajectories/Delta_v_flat_padded', pad_cell_rows(dv_flat_cells, 0));
write_h5_numeric(h5_filepath, '/trajectories/Delta_v_flat_mask',   pad_cell_rows(dv_mask_cells, 0));

% Store canonical hashes as uint8 ASCII matrix (N x 32) for universal HDF5 compatibility
hash_chars = char({arch.records.canon_hash}');
write_h5_numeric(h5_filepath, '/trajectories/canon_hash_ascii', uint8(hash_chars));

% Root attributes
h5writeatt(h5_filepath, '/', 'created_at',   arch.created_at);
h5writeatt(h5_filepath, '/', 'code_version', arch.opts.code_version);
h5writeatt(h5_filepath, '/', 'num_records',  int32(N));
h5writeatt(h5_filepath, '/', 'num_campaigns',int32(C));

% 4. Write Data Dictionary JSON
dict = build_data_dictionary(arch, h5_filepath);
fid = fopen(dict_filepath, 'w');
if fid ~= -1
    fwrite(fid, jsonencode(dict, 'PrettyPrint', true), 'char');
    fclose(fid);
end

f_info = dir(h5_filepath);
out_info = struct();
out_info.h5_filepath   = h5_filepath;
out_info.dict_filepath = dict_filepath;
out_info.num_records   = N;
out_info.num_campaigns = C;
out_info.file_size_mb  = f_info.bytes / (1024^2);
fprintf('Wrote %d trajectories (%d campaigns) to %s (%.2f MB) + dictionary %s\n', ...
    N, C, h5_filepath, out_info.file_size_mb, dict_filepath);
end

%% Helper: Create & Write Numeric Dataset
function write_h5_numeric(filepath, dset_name, val)
val_double = double(val);
sz = size(val_double);
h5create(filepath, dset_name, sz, 'Datatype', 'double');
h5write(filepath, dset_name, val_double);
end

%% Helper: Pad Row Vectors Across Records
function mat = stack_padded_rows(records, field_name, pad_val)
N = numel(records);
cells = cell(N, 1);
for i = 1:N
    cells{i} = records(i).(field_name)(:)';
end
mat = pad_cell_rows(cells, pad_val);
end

function mat = pad_cell_rows(cells, pad_val)
N = numel(cells);
max_len = max(cellfun(@numel, cells));
mat = pad_val * ones(N, max(1, max_len));
for i = 1:N
    v = cells{i};
    if ~isempty(v)
        mat(i, 1:numel(v)) = v;
    end
end
end

%% Helper: Build Structured Data Dictionary
function dict = build_data_dictionary(arch, h5_filepath)
dict = struct();
dict.dataset_file = h5_filepath;
dict.created_at   = arch.created_at;
dict.code_version = arch.opts.code_version;
dict.num_records  = numel(arch.records);
dict.num_campaigns= numel(arch.campaigns);
dict.epoch_zero   = 'MJD2000 = Julian Date - 2451544.5 (2000-01-01 00:00 UT)';
dict.mask_encoding= '1 = active physical variable used by trajectory; 0 = hidden gene (padded to 0.0)';

dict.fields = struct( ...
    'MJD2000_L',             struct('units', 'days since MJD2000', 'layer', 'design_var', 'desc', 'Launch epoch'), ...
    'MJD2000_A',             struct('units', 'days since MJD2000', 'layer', 'design_var', 'desc', 'Arrival epoch'), ...
    'TOF_padded',            struct('units', 'days',               'layer', 'design_var', 'desc', 'Leg times of flight for first swingby_max legs (unscaled physical days)'), ...
    'hp_padded',             struct('units', 'planet_radii',       'layer', 'design_var', 'desc', 'Normalized pericenter altitude h_bar = hp / R_planet for unpowered flybys'), ...
    'eta_padded',            struct('units', 'radians',            'layer', 'design_var', 'desc', 'Flyby B-plane rotation angle eta for unpowered flybys'), ...
    'dsm_loc_padded',        struct('units', 'fraction [0,1]',     'layer', 'design_var', 'desc', 'DSM epoch as fraction of leg TOF'), ...
    'Delta_v_flat_padded',   struct('units', 'km/s',               'layer', 'design_var', 'desc', 'Flattened [vx,vy,vz] heliocentric impulse vectors'), ...
    'swingby',               struct('units', 'integer count',      'layer', 'design_var', 'desc', 'Active number of gravity-assist swing-bys'), ...
    'planet_padded',         struct('units', 'integer ID (1..9)',  'layer', 'design_var', 'desc', 'Swing-by planet IDs (1=Mercury..6=Saturn)'), ...
    'DSM_padded',            struct('units', 'integer count',      'layer', 'design_var', 'desc', 'Number of DSMs per leg'), ...
    'dm',                    struct('units', '0 or 1',             'layer', 'design_var', 'desc', 'Flight direction: 0 = retrograde (dm_L=-1), 1 = prograde (dm_L=+1)'), ...
    'total_dv',              struct('units', 'km/s',               'layer', 'label',      'desc', 'Total mission delta-v (exact match to GA_Fitness_MGADSM)'), ...
    'dv_launch',             struct('units', 'km/s',               'layer', 'label',      'desc', 'Departure impulse magnitude'), ...
    'dv_dsm_total',          struct('units', 'km/s',               'layer', 'label',      'desc', 'Sum of all deep-space maneuver magnitudes'), ...
    'dv_sby_total',          struct('units', 'km/s',               'layer', 'label',      'desc', 'Sum of powered swing-by impulses (when DSM(l)==0)'), ...
    'dv_arrival',            struct('units', 'km/s',               'layer', 'label',      'desc', 'Arrival rendezvous impulse magnitude'), ...
    'lambert_revs_padded',   struct('units', 'integer count',      'layer', 'label',      'desc', 'Emergent Lambert full revolutions per leg: floor(nsol_best/2)'), ...
    'lambert_branch_padded', struct('units', '0, 1, or 2',         'layer', 'label',      'desc', 'Lambert branch per leg: 0=zero-rev, 1=left branch, 2=right branch') ...
);
end