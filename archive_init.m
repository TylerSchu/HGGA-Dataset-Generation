function arch = archive_init(opts)
% ARCHIVE_INIT Initializes the Quality-Diversity (QD) trajectory archive.
%
% Inputs:
%   opts - (Optional) struct:
%            .max_per_cell     (default: 10)  Max trajectories kept per QD cell
%            .max_per_family   (default: 100) Max trajectories kept per structural family
%            .min_canon_dist   (default: 1e-2) Minimum normalized Euclidean distance
%                                             in canonical space within a cell
%            .feas_threshold   (default: 200) Feasibility cutoff (km/s)
%            .code_version     (default: 'HGGA-QD-v1.0')

if nargin < 1 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'max_per_cell'),   opts.max_per_cell   = 10; end
if ~isfield(opts, 'max_per_family'), opts.max_per_family = 100; end
if ~isfield(opts, 'min_canon_dist'), opts.min_canon_dist = 1e-2; end
if ~isfield(opts, 'feas_threshold'), opts.feas_threshold = 200; end
if ~isfield(opts, 'code_version'),   opts.code_version   = 'HGGA-QD-v1.0'; end

arch = struct();
arch.opts       = opts;
arch.created_at = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));

% Fast O(1) lookup maps
arch.hash_map   = containers.Map('KeyType', 'char', 'ValueType', 'double');
arch.cell_map   = containers.Map('KeyType', 'char', 'ValueType', 'any');
arch.family_map = containers.Map('KeyType', 'char', 'ValueType', 'any');

% Stored campaigns and trajectory records
arch.campaigns  = struct([]);
arch.records    = struct([]);

% Running counters for efficiency and rejection tracking
arch.counts = struct( ...
    'total_submitted',     0, ...
    'rejected_infeasible', 0, ...
    'rejected_consistency',0, ...
    'rejected_window',     0, ...
    'rejected_duplicate',  0, ...
    'rejected_crowded',    0, ...
    'inserted_new',        0, ...
    'replaced_existing',   0);
end