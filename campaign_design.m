function campaigns = campaign_design(num_campaigns, opts)
% CAMPAIGN_DESIGN Generates stratified sub-campaigns across launch x TOF slices
% using Sobol sequences or Latin Hypercube Sampling (LHS).
%
% CHANGELOG (this revision):
%   - Targets expanded to every planet except Earth (home): Mercury, Venus,
%     Mars, Jupiter, Saturn, Uranus, Neptune. Added get_target_envelope
%     entries for Venus (2), Uranus (7), Neptune (8).
%   - DSM placement is now STRUCTURAL, not left open across every leg.
%     Previously every campaign used the same dsm_max_pattern (e.g.
%     [2,1,1,1,1]), which lets DSM_max > 0 on every leg simultaneously.
%     GA_Fitness_MGADSM's cons_DSM rule only requires that *some* leg
%     carry a DSM, so with DSM open everywhere the GA has to discover,
%     every generation, which leg(s) should carry it -- a combinatorial
%     search layered on top of the continuous search, and the swing-by
%     model for every DSM-adjacent leg is forced into the costlier
%     unpowered (hp, eta) form rather than the closed-form powered one.
%     Now each campaign designates ONE leg (occasionally two, see
%     opts.two_dsm_leg_frac) to carry DSM capability; every other leg is
%     hard-fixed to DSM_min = DSM_max = 0 (closed-form powered swing-bys,
%     no extra continuous genes). Diversity in "which leg has the DSM"
%     comes from varying the designated leg ACROSS campaigns instead of
%     asking one chromosome to solve for it.
%   - DSM count per designated leg is capped at 1 (not up to 2), per the
%     observed exponential cost growth past 1-2 DSMs in one leg.
%   - Per-component impulse bound (Delta_v_min/max) widened slightly for
%     the added outer-planet targets (Uranus/Neptune) where single
%     impulses may need to be larger; this is independent of the
%     archive-level total-dv feasibility cap (set in Nova_5k.m).

if nargin < 1 || isempty(num_campaigns), num_campaigns = 48; end
if nargin < 2 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'seed'),              opts.seed              = 2026; end
if ~isfield(opts, 'method'),            opts.method            = 'sobol'; end
if ~isfield(opts, 'targets'),           opts.targets           = [1, 2, 4, 5, 6, 7, 8]; end
if ~isfield(opts, 'swingby_min'),       opts.swingby_min       = 0; end
if ~isfield(opts, 'swingby_max'),       opts.swingby_max       = 4; end
if ~isfield(opts, 'zero_dsm_frac'),     opts.zero_dsm_frac     = 0.20; end
if ~isfield(opts, 'two_dsm_leg_frac'),  opts.two_dsm_leg_frac  = 0.15; end
if ~isfield(opts, 'launch_year_range'), opts.launch_year_range = [2000, 2028]; end

N_legs_max = opts.swingby_max + 1;

rng(opts.seed, 'twister');
dim = 7; % added one dimension relative to the prior version: which leg is designated for DSM
U = sample_unit_hypercube(num_campaigns, dim, opts.method, opts.seed);

jd_min = julian(1, 1, opts.launch_year_range(1));
jd_max = julian(1, 1, opts.launch_year_range(2));
total_span_days = jd_max - jd_min;

campaigns = cell(num_campaigns, 1);
n_targets = numel(opts.targets);

for c = 1:num_campaigns
    u = U(c, :);
    t_idx  = mod(c - 1, n_targets) + 1;
    target = opts.targets(t_idx);

    num_slices = max(1, floor(num_campaigns / n_targets));
    slice_idx  = floor((c - 1) / n_targets);
    slice_span = total_span_days / num_slices;

    slice_jd_min = jd_min + slice_idx * slice_span;
    jdate_L_i    = round(slice_jd_min + u(1) * max(1, slice_span - 365));
    L_width      = round(30 + u(2) * 60);
    jdate_L_f    = jdate_L_i + L_width;

    [tof_range_tot, leg_tof_min, leg_tof_max, p_min, p_max, dv_lim, hp_up] = ...
        get_target_envelope(target, opts.swingby_max);

    mean_tof  = round(tof_range_tot(1) + u(3) * (tof_range_tot(2) - tof_range_tot(1)));
    A_width   = round(45 + u(4) * 90);
    jdate_A_i = jdate_L_i + mean_tof;
    jdate_A_f = jdate_A_i + A_width;

    is_zero_dsm = (u(5) < opts.zero_dsm_frac);

    cfg = struct();
    cfg.name          = sprintf('Strat_Camp%03d_T%d', c, target);
    cfg.Home_planet   = 3;
    cfg.Target_planet = target;
    cfg.jdate_L_i     = jdate_L_i;
    cfg.jdate_L_f     = jdate_L_f;
    cfg.jdate_A_i     = jdate_A_i;
    cfg.jdate_A_f     = jdate_A_f;
    cfg.swingby_min   = opts.swingby_min;
    cfg.swingby_max   = opts.swingby_max;
    cfg.TOF_min_days  = leg_tof_min;
    cfg.TOF_max_days  = leg_tof_max;
    cfg.tof_scale_divisor = 5;
    cfg.planet_min    = p_min;
    cfg.planet_max    = p_max;

    DSM_min_arr = zeros(1, N_legs_max);
    DSM_max_arr = zeros(1, N_legs_max);
    designated_legs = [];

    if ~is_zero_dsm
        % Pick ONE designated DSM-eligible leg (occasionally two), rather
        % than leaving every leg open. Leg 1 (first leg, post-launch) is
        % the structurally cheapest and most common DSM location
        % (matches the paper's EVM/Cassini precedent), so bias toward it
        % but still explore later legs across the campaign pool.
        n_legs_here = N_legs_max;
        leg_choices = 1:n_legs_here;
        weights = ones(1, n_legs_here);
        weights(1) = 2; % bias toward leg 1
        cdf = cumsum(weights) / sum(weights);
        pick_idx = find(u(6) <= cdf, 1, 'first');
        if isempty(pick_idx), pick_idx = n_legs_here; end
        pick_leg = leg_choices(pick_idx);
        designated_legs = pick_leg;

        DSM_min_arr(pick_leg) = 0;  % GA still free to choose 0 or 1; cons_DSM forces >=1 DSM total across the campaign
        DSM_max_arr(pick_leg) = 1;  % HARD CAP: at most 1 DSM in the designated leg

        if u(7) < opts.two_dsm_leg_frac && n_legs_here > 1
            other_choices = setdiff(leg_choices, pick_leg);
            if ~isempty(other_choices)
                pick_leg2 = other_choices(max(1, floor(u(6)*numel(other_choices)) + 1));
                DSM_min_arr(pick_leg2) = 0;
                DSM_max_arr(pick_leg2) = 1;
                designated_legs(end+1) = pick_leg2; %#ok<AGROW>
            end
        end
    end

    cfg.DSM_min = DSM_min_arr;
    cfg.DSM_max = DSM_max_arr;

    cfg.Delta_v_min = -dv_lim;
    cfg.Delta_v_max =  dv_lim;
    cfg.eta_min     = 0;
    cfg.eta_max     = 2*pi;
    cfg.hp_min      = 0.1;
    cfg.hp_max      = hp_up;
    cfg.dm_min      = 0;
    cfg.dm_max      = 1;

    camp = build_campaign(cfg);
    camp.campaign_id     = c;
    camp.is_zero_dsm     = is_zero_dsm;
    camp.designated_legs = designated_legs;
    campaigns{c}          = camp;
end

campaigns = vertcat(campaigns{:});
end

%% Helper: Target-Specific Physical Envelopes
function [tof_tot, leg_min, leg_max, p_min, p_max, dv_lim, hp_up] = get_target_envelope(target, s_max)
switch target
    case 1 % Mercury (inner solar system, Earth/Venus/Mercury flybys)
        tof_tot = [350, 1200];
        leg_min = 60  * ones(1, s_max);
        leg_max = 420 * ones(1, s_max);
        p_min   = 1   * ones(1, s_max);
        p_max   = 3   * ones(1, s_max);
        dv_lim  = 6;
        hp_up   = 3;
    case 2 % Venus (Earth/Venus flybys, shortest-TOF inner target)
        tof_tot = [120, 450];
        leg_min = 40  * ones(1, s_max);
        leg_max = 250 * ones(1, s_max);
        p_min   = 2   * ones(1, s_max);
        p_max   = 3   * ones(1, s_max);
        dv_lim  = 6;
        hp_up   = 3;
    case 4 % Mars (Venus/Earth/Mars flybys)
        tof_tot = [280, 750];
        leg_min = 80  * ones(1, s_max);
        leg_max = 350 * ones(1, s_max);
        p_min   = 2   * ones(1, s_max);
        p_max   = 3   * ones(1, s_max);
        dv_lim  = 6;
        hp_up   = 3;
    case 5 % Jupiter (Venus/Earth/Mars flybys)
        tof_tot = [900, 2600];
        leg_min = 120 * ones(1, s_max);
        leg_max = 950 * ones(1, s_max);
        p_min   = 2   * ones(1, s_max);
        p_max   = 4   * ones(1, s_max);
        dv_lim  = 8;
        hp_up   = 8;
    case 6 % Saturn (Venus/Earth/Mars/Jupiter flybys)
        tof_tot = [1800, 3600];
        leg_min = 100  * ones(1, s_max);
        leg_max = 1100 * ones(1, s_max);
        p_min   = 2    * ones(1, s_max);
        p_max   = [4 * ones(1, max(0, s_max-1)), 5];
        dv_lim  = 8;
        hp_up   = 5;
    case 7 % Uranus (needs Jupiter or Saturn assist; long TOF, wide dv)
        tof_tot = [2800, 5200];
        leg_min = 150  * ones(1, s_max);
        leg_max = 1400 * ones(1, s_max);
        p_min   = 2    * ones(1, s_max);
        p_max   = [4 * ones(1, max(0, s_max-1)), 6];
        dv_lim  = 10;
        hp_up   = 6;
    case 8 % Neptune (longest TOF, typically needs Jupiter assist)
        tof_tot = [3600, 6500];
        leg_min = 150  * ones(1, s_max);
        leg_max = 1600 * ones(1, s_max);
        p_min   = 2    * ones(1, s_max);
        p_max   = [4 * ones(1, max(0, s_max-1)), 6];
        dv_lim  = 10;
        hp_up   = 6;
    otherwise
        tof_tot = [400, 1500];
        leg_min = 80  * ones(1, s_max);
        leg_max = 600 * ones(1, s_max);
        p_min   = 2   * ones(1, s_max);
        p_max   = 4   * ones(1, s_max);
        dv_lim  = 6;
        hp_up   = 4;
end
end

%% Helper: Sobol / Stratified LHS Sampler
function U = sample_unit_hypercube(N, D, method, seed)
if strcmpi(method, 'sobol') && exist('sobolset', 'file') == 2
    p = sobolset(D, 'Skip', 1000 + seed);
    p = scramble(p, 'MatousekAffineOwen');
    U = net(p, N);
elseif exist('lhsdesign', 'file') == 2
    U = lhsdesign(N, D);
else
    U = zeros(N, D);
    for d = 1:D
        perm = randperm(N)';
        U(:, d) = (perm - rand(N, 1)) / N;
    end
end
end
