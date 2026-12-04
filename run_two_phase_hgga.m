function result = run_two_phase_hgga(campaign, opts)
% RUN_TWO_PHASE_HGGA Revives the paper's/HGGA-doc two-phase search
% (HGGA_Documentation.pdf Sec. 7.2) to cut combinatorial search cost.
%
% PHASE 1 (structural, cheap): all DSM forced OFF (zero-DSM model) across
%   the campaign's full wide launch/arrival/TOF/planet ranges. This finds
%   a good swing-by sequence and approximate dates/TOF using only the
%   closed-form powered swing-by model -- no (hp, eta) unpowered-swingby
%   genes, no DSM epoch/impulse genes, and no "which leg has the DSM"
%   combinatorics. Much smaller N_dv, much faster per-eval and per-gen.
%
% PHASE 2 (refinement, narrow): the swing-by sequence found in Phase 1 is
%   FIXED (planet_min = planet_max = found sequence), and the launch/
%   arrival/TOF windows are narrowed around the Phase 1 solution. DSM is
%   then turned on only on the leg(s) campaign.designated_legs already
%   specifies (set by campaign_design.m), each capped at DSM_max = 1.
%   The GA now only has to refine impulse/epoch values on an
%   already-known-good structure, instead of re-discovering structure and
%   impulse placement simultaneously.
%
% Both phases' feasible harvested individuals are returned, each tagged
% with the (distinct) campaign struct that reconstructs them, so the
% caller can archive_insert() both phases' results.
%
% Inputs:
%   campaign - struct from campaign_design.m (carries .config,
%              .designated_legs, .is_zero_dsm, .campaign_id)
%   opts     - (Optional) struct:
%                .phase1 (struct passed to run_short_hgga for phase 1)
%                .phase2 (struct passed to run_short_hgga for phase 2)
%                .narrow_tof_frac  (default 0.25, +/- fraction of phase-1 TOF)
%                .narrow_date_days (default 20, +/- days around phase-1 dates)
%                .feas_threshold   (default 25, matches archive cap)
%                .phase2_id_offset (default 100000, keeps phase-2 campaign
%                                   ids distinct from phase-1 in the archive)
%
% Output: struct with fields
%   .phase1_campaign, .phase1_result  (from run_short_hgga, may be harvest-empty)
%   .phase2_campaign, .phase2_result  (empty/omitted if phase 1 found nothing
%                                       feasible or campaign.is_zero_dsm is true)
%   .used_two_phase (false if campaign.is_zero_dsm -- phase 1 IS the result)

if nargin < 2 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'phase1'), opts.phase1 = struct(); end
if ~isfield(opts, 'phase2'), opts.phase2 = struct(); end
if ~isfield(opts.phase1, 'PopulationSize'), opts.phase1.PopulationSize = 100; end
if ~isfield(opts.phase1, 'MaxGenerations'),  opts.phase1.MaxGenerations = 15; end
if ~isfield(opts.phase2, 'PopulationSize'), opts.phase2.PopulationSize = 100; end
if ~isfield(opts.phase2, 'MaxGenerations'),  opts.phase2.MaxGenerations = 18; end
if ~isfield(opts, 'narrow_tof_frac'),   opts.narrow_tof_frac   = 0.25; end
if ~isfield(opts, 'narrow_date_days'),  opts.narrow_date_days  = 20; end
if ~isfield(opts, 'feas_threshold'),    opts.feas_threshold    = 25; end
if ~isfield(opts, 'phase2_id_offset'),  opts.phase2_id_offset  = 100000; end

opts.phase1.feas_threshold = opts.feas_threshold;
opts.phase2.feas_threshold = opts.feas_threshold;

result = struct();
result.used_two_phase  = ~campaign.is_zero_dsm;
result.phase1_campaign = [];
result.phase1_result   = [];
result.phase2_campaign = [];
result.phase2_result   = [];

cfg = campaign.config;
N_legs_max = cfg.swingby_max + 1;

%% ---- PHASE 1: structural, zero-DSM, wide windows ----
cfg1 = cfg;
cfg1.DSM_min = zeros(1, N_legs_max);
cfg1.DSM_max = zeros(1, N_legs_max);
camp1 = build_campaign(cfg1);
camp1.campaign_id     = campaign.campaign_id;
camp1.is_zero_dsm     = true;
camp1.designated_legs = [];

res1 = run_short_hgga(camp1, opts.phase1);
result.phase1_campaign = camp1;
result.phase1_result   = res1;

if campaign.is_zero_dsm || isempty(campaign.designated_legs)
    % This campaign was already designated pure-MGA (zero-DSM); Phase 1
    % IS the full answer, no refinement phase needed.
    return;
end

if isempty(res1.harvest_X)
    % Phase 1 found nothing feasible at all; narrowing around nothing is
    % meaningless, so skip Phase 2 rather than run it on the wide (and
    % expensive) original windows.
    return;
end

%% ---- Extract the best Phase-1 structure to seed Phase 2 ----
[~, best_i] = min(res1.harvest_F);
Xbest1 = res1.harvest_X(best_i, :);
dec1   = decode_X(Xbest1, camp1.data);

if dec1.swingby == 0
    found_planet_seq = [];
else
    found_planet_seq = dec1.planet_n; % length == dec1.swingby, may be < swingby_max
end

%% ---- PHASE 2: fixed sequence, narrowed windows, designated-leg DSM on ----
cfg2 = cfg;
cfg2.swingby_min = dec1.swingby;
cfg2.swingby_max = dec1.swingby;

if dec1.swingby > 0
    cfg2.planet_min = found_planet_seq;
    cfg2.planet_max = found_planet_seq;
else
    cfg2.planet_min = [];
    cfg2.planet_max = [];
end

cfg2.jdate_L_i = max(cfg.jdate_L_i, dec1.jdate_L - opts.narrow_date_days);
cfg2.jdate_L_f = min(cfg.jdate_L_f, dec1.jdate_L + opts.narrow_date_days);
if cfg2.jdate_L_i >= cfg2.jdate_L_f
    cfg2.jdate_L_i = dec1.jdate_L;
    cfg2.jdate_L_f = dec1.jdate_L; % fixed launch date if window collapses
end

cfg2.jdate_A_i = max(cfg.jdate_A_i, dec1.jdate_A - opts.narrow_date_days);
cfg2.jdate_A_f = min(cfg.jdate_A_f, dec1.jdate_A + opts.narrow_date_days);
if cfg2.jdate_A_i >= cfg2.jdate_A_f
    cfg2.jdate_A_i = dec1.jdate_A;
    cfg2.jdate_A_f = dec1.jdate_A;
end

if dec1.swingby > 0
    tof_found = dec1.TOF(1:dec1.swingby); % physical days, first swingby legs
    leg_min = max(cfg.TOF_min_days(1:dec1.swingby), tof_found * (1 - opts.narrow_tof_frac));
    leg_max = min(cfg.TOF_max_days(1:dec1.swingby), tof_found * (1 + opts.narrow_tof_frac));
    bad = leg_min >= leg_max;
    leg_max(bad) = leg_min(bad) + 1; % guard degenerate collapse
    cfg2.TOF_min_days = leg_min;
    cfg2.TOF_max_days = leg_max;
else
    cfg2.TOF_min_days = [];
    cfg2.TOF_max_days = [];
    % With no legs left to scale, build_campaign's tof_scale_divisor
    % branch would otherwise compute max([]) / divisor = [] and fail
    % assigning into data(28,1) (a scalar slot). Clearing it here lets
    % build_campaign fall through to its own safe default; the value is
    % functionally unused anyway once swingby == 0 (decode_X's TOF_v(1:0)
    % is empty regardless of what tof_max_const is).
    cfg2.tof_scale_divisor = [];
end

% DSM pattern: keep campaign_design's designated-leg assignment (already
% in cfg.DSM_min/DSM_max, capped at 1 per leg) -- this is the whole point
% of Phase 2, so cfg2.DSM_min/DSM_max are inherited unchanged from cfg.

camp2 = build_campaign(cfg2);
camp2.campaign_id     = campaign.campaign_id + opts.phase2_id_offset;
camp2.is_zero_dsm     = false;
camp2.designated_legs = campaign.designated_legs;

res2 = run_short_hgga(camp2, opts.phase2);
result.phase2_campaign = camp2;
result.phase2_result   = res2;
end
