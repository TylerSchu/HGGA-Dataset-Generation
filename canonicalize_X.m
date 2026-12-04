function [canon_vec, canon_hash, dec] = canonicalize_X(X_or_dec, data_in, tol_opts)
% CANONICALIZE_X Produces the canonical effective vector (with hidden genes
% zeroed and continuous variables rounded to physical tolerances) and a
% deterministic hex fingerprint for O(1) archive deduplication.
%
% Inputs:
%   X_or_dec - Either a 1 x N_dv raw chromosome X OR a struct from decode_X(X)
%   data_in  - (Optional) 30 x N_legs_max data matrix (used if X_or_dec is raw X)
%   tol_opts - (Optional) struct of rounding tolerances in physical units:
%                .date_days (default: 1e-3)
%                .tof_days  (default: 1e-3)
%                .hp        (default: 1e-4)
%                .eta_rad   (default: 1e-4)
%                .dsm_loc   (default: 1e-4)
%                .dv_kms    (default: 1e-4)

if nargin < 2, data_in = []; end
if nargin < 3 || isempty(tol_opts), tol_opts = struct(); end

if ~isfield(tol_opts, 'date_days'), tol_opts.date_days = 1e-3; end
if ~isfield(tol_opts, 'tof_days'),  tol_opts.tof_days  = 1e-3; end
if ~isfield(tol_opts, 'hp'),        tol_opts.hp        = 1e-4; end
if ~isfield(tol_opts, 'eta_rad'),   tol_opts.eta_rad   = 1e-4; end
if ~isfield(tol_opts, 'dsm_loc'),   tol_opts.dsm_loc   = 1e-4; end
if ~isfield(tol_opts, 'dv_kms'),    tol_opts.dv_kms    = 1e-4; end

% 1. Decode if raw chromosome X was passed
if isstruct(X_or_dec)
    dec = X_or_dec;
else
    dec = decode_X(X_or_dec, data_in);
end

% 2. Build Per-Slot Tolerance Vector Matching dec.effective_vec Layout:
% [MJD2000_L, MJD2000_A, TOF_padded, hp_padded, eta_padded, ...
%  dsm_loc_padded, Delta_v_padded_flat, swingby, planet_padded, DSM_padded, dm]
n_tof = numel(dec.TOF_padded);
n_hp  = numel(dec.hp_padded);
n_eta = numel(dec.eta_padded);
n_loc = numel(dec.dsm_loc_padded);
n_dv  = numel(dec.Delta_v_padded);
n_int = 1 + numel(dec.planet_padded) + numel(dec.DSM_padded) + 1;

tol_vec = [ ...
    tol_opts.date_days, tol_opts.date_days, ...
    tol_opts.tof_days * ones(1, n_tof), ...
    tol_opts.hp       * ones(1, n_hp), ...
    tol_opts.eta_rad  * ones(1, n_eta), ...
    tol_opts.dsm_loc  * ones(1, n_loc), ...
    tol_opts.dv_kms   * ones(1, n_dv), ...
    ones(1, n_int) ... % Exact integer slots
];

% 3. Mask Hidden Genes & Quantize Active Continuous Variables
masked_vec = dec.effective_vec .* dec.effective_mask;
canon_vec  = round(masked_vec ./ tol_vec) .* tol_vec;

% Normalize negative zero (-0.0 -> +0.0) so IEEE-754 bytes are identical
canon_vec(canon_vec == 0) = 0;

% Include Home_planet and Target_planet in the hash byte stream so
% trajectories from different campaigns cannot collide
hash_payload = [double(dec.Home_planet), double(dec.Target_planet), ...
                double(canon_vec), double(dec.effective_mask)];

% 4. Compute Deterministic Hex Fingerprint
canon_hash = bytes_to_hex_hash(typecast(hash_payload, 'uint8'));
end

function hex_str = bytes_to_hex_hash(byte_arr)
% Uses Java MD5 if available, otherwise 64-bit FNV-1a fallback
if usejava('jvm')
    md = java.security.MessageDigest.getInstance('MD5');
    md.update(byte_arr);
    digest = typecast(md.digest(), 'uint8');
    hex_str = lower(reshape(dec2hex(digest, 2).', 1, []));
else
    % 64-bit FNV-1a fallback
    h = uint64(14695981039346656037);
    prime = uint64(1099511628211);
    for k = 1:numel(byte_arr)
        h = bitxor(h, uint64(byte_arr(k)));
        h = h * prime;
    end
    hex_str = lower(dec2hex(h, 16));
end
end