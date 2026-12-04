function traj = reconstruct_trajectory(X, campaign_or_data, opts)
% RECONSTRUCT_TRAJECTORY Rebuilds the full MGADSM trajectory from chromosome X
% without printing or plotting. Shares decode_X.m with the archive pipeline,
% records emergent Lambert revolution counts and branches per leg, computes
% canonical hash & descriptors, and verifies exact consistency with GA_Fitness_MGADSM(X).

global mu revmax data;

if nargin < 3 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'verify_fitness'), opts.verify_fitness = true; end
if ~isfield(opts, 'sample_points'),  opts.sample_points  = 0; end
if ~isfield(opts, 'tol'),            opts.tol            = 1e-10; end

if nargin >= 2 && ~isempty(campaign_or_data)
    if isstruct(campaign_or_data)
        data_in   = campaign_or_data.data;
        mu_in     = campaign_or_data.mu;
        revmax_in = campaign_or_data.revmax;
        mu        = mu_in;
        revmax    = revmax_in;
        data      = data_in;
    else
        data_in   = campaign_or_data;
        data      = data_in;
        mu_in     = mu;
        revmax_in = revmax;
    end
else
    data_in   = data;
    mu_in     = mu;
    revmax_in = revmax;
end

% 1. Decode X via shared decode_X function & Canonicalize
[canon_vec, canon_hash, dec] = canonicalize_X(X, data_in);

% Initialize Trajectory Output Struct
traj = struct();
traj.is_feasible     = false;
traj.infeas_reason   = '';
traj.total_dv        = 200;
traj.dv_launch       = 0;
traj.dv_dsm_total    = 0;
traj.dv_sby_total    = 0;
traj.dv_arrival      = 0;
traj.dv_per_leg      = [];
traj.lambert_idx     = [];
traj.lambert_revs    = [];
traj.lambert_branch  = [];
traj.lambert_nsol    = [];
traj.decoded         = dec;
traj.canon_vec       = canon_vec;
traj.canon_hash      = canon_hash;
traj.descriptors     = struct();
traj.legs            = struct([]);
traj.swingbys        = struct([]);
traj.consistency_ok  = true;
traj.fitness_diff    = 0;

% 2. Early Feasibility Checks (matching GA_Fitness_MGADSM.m lines 123-155)
if min(dec.planet_m) == 0 || dec.planet_m(end-1) == dec.Target_planet
    traj.infeas_reason = 'Invalid planet sequence (planet 0 or last swingby == Target_planet)';
    traj.descriptors   = compute_descriptors(traj, campaign_or_data);
    traj = run_consistency_check(traj, X, opts);
    return;
end

if dec.cons_DSM == 1 && sum(dec.DSM) == 0
    traj.infeas_reason = 'Zero total DSMs when cons_DSM == 1';
    traj.descriptors   = compute_descriptors(traj, campaign_or_data);
    traj = run_consistency_check(traj, X, opts);
    return;
end

if dec.TOF_last <= 10
    traj.infeas_reason = 'Last leg TOF <= 10 days';
    traj.descriptors   = compute_descriptors(traj, campaign_or_data);
    traj = run_consistency_check(traj, X, opts);
    return;
end

% 3. Compute Planet Ephemerides at Encounter Dates
N_legs   = dec.N_legs;
r_planet = zeros(N_legs + 1, 3);
v_planet = zeros(N_legs + 1, 3);

for cnt5 = 1:(N_legs + 1)
    [rp, vp, ~, ~] = pleph_an(dec.jdate(cnt5), dec.planet_m(cnt5));
    r_planet(cnt5, 1:3) = rp;
    v_planet(cnt5, 1:3) = vp;
end
traj.r_planet = r_planet;
traj.v_planet = v_planet;

% 4. Fly Each Leg
coun99 = 0;
cost_L = zeros(1, N_legs);
dv_dsm_per_leg = zeros(1, N_legs);
dv_sby_per_leg = zeros(1, N_legs);
lambert_idx    = zeros(1, N_legs);
lambert_revs   = zeros(1, N_legs);
lambert_branch = zeros(1, N_legs);
lambert_nsol   = zeros(1, N_legs);

legs_list = repmat(struct( ...
    'leg_idx', 0, 'from_planet', 0, 'to_planet', 0, ...
    'TOF_days', 0, 'DSM_count', 0, 'RI', [], 'VF', [], 'RF', [], 'VI', [], ...
    'dsm_epochs_mjd2000', [], 'dsm_dv_vecs', [], 'dsm_dv_mags', [], ...
    'lambert_tof_sec', 0, 'lambert_nsol', 0, 'lambert_best_idx', 0, ...
    'lambert_revs', 0, 'lambert_branch', 0, ...
    'cost_launch', 0, 'cost_dsm', 0, 'cost_sby', 0, 'cost_arrival', 0, ...
    'cost_leg', 0, 'sampled_r', [], 'sampled_t', []), 1, N_legs);

if dec.swingby > 0
    sby_list = repmat(struct( ...
        'swingby_idx', 0, 'planet_id', 0, 'MJD2000', 0, ...
        'is_powered', false, 'hp_km', 0, 'r_per_km', 0, 'r_per_min_km', 0, ...
        'delta_rad', 0, 'delta_max_rad', 0, 'eta_rad', NaN, ...
        'V_inf_in', [0 0 0], 'V_inf_out', [0 0 0], 'v_inf_mag', 0, ...
        'dv_sby_vec', [0 0 0], 'dv_sby_mag', 0), 1, dec.swingby);
else
    sby_list = struct([]);
end

V_inf_M = [0 0 0];
v_inf   = 0;
V_inf_P = [0; 0; 0];

for count7 = 1:N_legs
    N_orbits = dec.DSM(count7) + 3;
    TOF_L    = dec.TOF(count7) * 24 * 3600; % seconds

    RI = zeros(N_orbits, 3);
    RF = zeros(N_orbits - 1, 3);
    VI = zeros(N_orbits, 3);
    VF = zeros(N_orbits - 1, 3);

    RF(1, 1:3) = r_planet(count7, 1:3);
    RI(1, 1:3) = RF(1, 1:3);
    VF(1, 1:3) = v_planet(count7, 1:3);
    VI(1, 1:3) = VF(1, 1:3);

    Delta_v_L = dec.leg_Delta_v{count7};
    if count7 > 1 && dec.DSM(count7) ~= 0
        if isempty(Delta_v_L)
            Delta_v_L = V_inf_P';
        else
            Delta_v_L = [V_inf_P'; Delta_v_L]; %#ok<AGROW>
        end
    end
    dsm_loc_L = dec.leg_dsm_loc{count7};

    if dec.DSM(count7) > 1
        delta_dsm_loc = diff(dsm_loc_L);
        if min(delta_dsm_loc) <= 0
            traj.infeas_reason = sprintf('Leg %d: non-increasing dsm_loc fractions', count7);
            traj.descriptors   = compute_descriptors(traj, campaign_or_data);
            traj = run_consistency_check(traj, X, opts);
            return;
        end
    end

    check_const = 0;
    dTOF = zeros(1, max(1, N_orbits - 2));
    for count2 = 2:(N_orbits - 2)
        RI(count2, 1:3) = RF(count2-1, 1:3);
        VI(count2, 1:3) = VF(count2-1, 1:3) + Delta_v_L(count2-1, 1:3);

        h_unit = uvector(cross(RI(count2, 1:3), VI(count2, 1:3)));
        if h_unit == 1.0e99
            check_const = 1;
            break;
        elseif h_unit(3) == -1
            check_const = 1;
            break;
        else
            dTOF(count2) = TOF_L * dsm_loc_L(count2-1);
            [r_kp, v_kp] = propagateKEP(RI(count2, 1:3)', VI(count2, 1:3)', dTOF(count2), mu_in);
            RF(count2, 1:3) = r_kp;
            VF(count2, 1:3) = v_kp;
        end
    end

    if check_const == 1
        traj.infeas_reason = sprintf('Leg %d: degenerate or retrograde h_unit on Kepler arc', count7);
        traj.descriptors   = compute_descriptors(traj, campaign_or_data);
        traj = run_consistency_check(traj, X, opts);
        return;
    end

    if dec.DSM(count7) > 0
        TOF_sum = sum(dTOF);
        dTOF_FT = TOF_L - TOF_sum;
    else
        dTOF_FT = TOF_L;
    end

    if dTOF_FT <= 0
        traj.infeas_reason = sprintf('Leg %d: non-positive Lambert TOF (dTOF_FT <= 0)', count7);
        traj.descriptors   = compute_descriptors(traj, campaign_or_data);
        traj = run_consistency_check(traj, X, opts);
        return;
    end

    RI(N_orbits, 1:3) = r_planet(count7+1, 1:3);
    VI(N_orbits, 1:3) = v_planet(count7+1, 1:3);

    if dec.dm == 0
        dm_L = -1;
    else
        dm_L = 1;
    end

    [SV1, nsol] = lambfunc(RF(N_orbits-2, 1:3), RI(N_orbits, 1:3), dTOF_FT, dm_L, revmax_in);
    if nsol == 0
        traj.infeas_reason = sprintf('Leg %d: lambfunc returned nsol == 0', count7);
        traj.descriptors   = compute_descriptors(traj, campaign_or_data);
        traj = run_consistency_check(traj, X, opts);
        return;
    end

    cost = zeros(1, nsol);
    min_cost  = Inf;
    nsol_best = 1;

    for cnt9 = 1:nsol
        vv = SV1(4:6, cnt9);
        if count7 == 1
            cost(cnt9) = norm(vv' - VF(N_orbits-2, 1:3));
        elseif count7 ~= 1 && dec.DSM(count7) ~= 0
            cost(cnt9) = norm(vv' - VF(N_orbits-2, 1:3));
        elseif count7 ~= 1 && dec.DSM(count7) == 0
            V_inf_M_u = V_inf_M / v_inf;
            ip = dec.planet_n(count7-1);
            [R_planet, mu_planet, ~] = planet_constant(ip);
            r_per_min = (1 + dec.hp_min) * R_planet;
            delta_max = asin(1 / (1 + (r_per_min * v_inf^2 / mu_planet)));

            V_inf_star   = vv' - v_planet(count7, 1:3);
            V_inf_star_u = V_inf_star / norm(V_inf_star);
            delta1       = acos(dot(V_inf_star_u, V_inf_M_u)) / 2;

            if delta1 <= delta_max
                V_inf_2 = v_inf * V_inf_star_u;
            else
                Z_normal   = cross(V_inf_M, V_inf_star);
                Z_normal_u = Z_normal / norm(Z_normal);
                X_unit     = V_inf_M_u;
                Y_unit     = cross(Z_normal_u, X_unit);
                V_inf_2    = v_inf * (cos(2*delta_max)*X_unit + sin(2*delta_max)*Y_unit);
            end
            cost(cnt9) = norm(V_inf_2 + v_planet(count7, 1:3) - vv');
        end

        if count7 == N_legs
            [~, vvv]   = propagateKEP(RF(N_orbits-2, 1:3)', vv, dTOF_FT, mu_in);
            cost(cnt9) = cost(cnt9) + norm(VI(N_orbits, 1:3) - vvv');
        end

        if cnt9 == 1 || min_cost > cost(cnt9)
            min_cost  = cost(cnt9);
            nsol_best = cnt9;
            VI(N_orbits-1, 1:3) = vv;
        end
    end

    [r_end, v_end] = propagateKEP(RF(N_orbits-2, 1:3)', VI(N_orbits-1, 1:3)', dTOF_FT, mu_in);
    if ~(norm(v_end) < 10000)
        traj.infeas_reason = sprintf('Leg %d: final velocity norm >= 10000 km/s', count7);
        traj.descriptors   = compute_descriptors(traj, campaign_or_data);
        traj = run_consistency_check(traj, X, opts);
        return;
    end

    RF(N_orbits-1, 1:3) = r_end;
    VF(N_orbits-1, 1:3) = v_end;
    RI(N_orbits-1, 1:3) = RF(N_orbits-2, 1:3);

    lambert_nsol(count7)   = nsol;
    lambert_idx(count7)    = nsol_best;
    lambert_revs(count7)   = floor(nsol_best / 2);
    if nsol_best == 1
        lambert_branch(count7) = 0;
    elseif mod(nsol_best, 2) == 0
        lambert_branch(count7) = 1;
    else
        lambert_branch(count7) = 2;
    end

    cost_Sby0 = 0;
    if count7 ~= 1 && dec.DSM(count7) == 0
        sby_idx   = count7 - 1;
        V_inf_M_u = V_inf_M / v_inf;
        ip        = dec.planet_n(sby_idx);
        [R_planet, mu_planet, ~] = planet_constant(ip);
        r_per_min = (1 + dec.hp_min) * R_planet;
        delta_max = asin(1 / (1 + (r_per_min * v_inf^2 / mu_planet)));

        V_inf_star   = VI(2, 1:3) - v_planet(count7, 1:3);
        V_inf_star_u = V_inf_star / norm(V_inf_star);
        delta1       = acos(dot(V_inf_star_u, V_inf_M_u)) / 2;

        if delta1 <= delta_max
            V_inf_2 = v_inf * V_inf_star_u;
            delta_actual = delta1;
        else
            Z_normal   = cross(V_inf_M, V_inf_star);
            Z_normal_u = Z_normal / norm(Z_normal);
            X_unit     = V_inf_M_u;
            Y_unit     = cross(Z_normal_u, X_unit);
            V_inf_2    = v_inf * (cos(2*delta_max)*X_unit + sin(2*delta_max)*Y_unit);
            delta_actual = delta_max;
        end
        r_per_actual = mu_planet * (1/sin(delta_actual) - 1) / v_inf^2;
        hp_actual    = r_per_actual - R_planet;
        dv_sby_vec   = VI(2, 1:3) - (V_inf_2 + v_planet(count7, 1:3));
        cost_Sby0    = norm(V_inf_2 + v_planet(count7, 1:3) - VI(2, 1:3));

        sby_list(sby_idx).swingby_idx   = sby_idx;
        sby_list(sby_idx).planet_id     = ip;
        sby_list(sby_idx).MJD2000       = dec.MJD2000_nodes(count7);
        sby_list(sby_idx).is_powered    = true;
        sby_list(sby_idx).hp_km         = hp_actual;
        sby_list(sby_idx).r_per_km      = r_per_actual;
        sby_list(sby_idx).r_per_min_km  = r_per_min;
        sby_list(sby_idx).delta_rad     = delta_actual;
        sby_list(sby_idx).delta_max_rad = delta_max;
        sby_list(sby_idx).eta_rad       = NaN;
        sby_list(sby_idx).V_inf_in      = V_inf_M;
        sby_list(sby_idx).V_inf_out     = V_inf_2;
        sby_list(sby_idx).v_inf_mag     = v_inf;
        sby_list(sby_idx).dv_sby_vec    = dv_sby_vec;
        sby_list(sby_idx).dv_sby_mag    = cost_Sby0;
    end

    if count7 ~= N_legs
        V_inf_M = VF(N_orbits-1, 1:3) - VI(N_orbits, 1:3);
        v_inf   = norm(V_inf_M);

        if dec.DSM(count7+1) ~= 0
            coun99 = coun99 + 1;
            eta_L  = dec.eta_raw(coun99);
            ip     = dec.planet_n(count7);
            [R_planet, mu_planet, ~] = planet_constant(ip);
            hp_L   = dec.hp_raw(coun99) * R_planet;
            r_per  = R_planet + hp_L;
            delta  = asin(1 / (1 + (r_per * v_inf^2 / mu_planet)));

            V_inf_P_local = v_inf * [cos(2*delta); sin(2*delta); 0];
            V_inf_M_u     = V_inf_M / v_inf;
            ii            = V_inf_M_u;

            N_vec = cross([0; 0; 1], ii);
            if N_vec(2) > 0
                Omga = acos(N_vec(1) / norm(N_vec));
            else
                Omga = 2*pi - acos(N_vec(1) / norm(N_vec));
            end
            incln = acos(ii(3));

            tempvec1 = rot3([1; 0; 0], -eta_L);
            tempvec2 = rot1(tempvec1, -incln);
            jj       = rot3(tempvec2, -Omga);
            kk       = cross(ii, jj);
            CC       = [ii; jj; kk / norm(kk)];
            V_inf_P  = CC' * V_inf_P_local;

            sby_list(count7).swingby_idx   = count7;
            sby_list(count7).planet_id     = ip;
            sby_list(count7).MJD2000       = dec.MJD2000_nodes(count7+1);
            sby_list(count7).is_powered    = false;
            sby_list(count7).hp_km         = hp_L;
            sby_list(count7).r_per_km      = r_per;
            sby_list(count7).r_per_min_km  = (1 + dec.hp_min) * R_planet;
            sby_list(count7).delta_rad     = delta;
            sby_list(count7).delta_max_rad = asin(1 / (1 + ((1 + dec.hp_min)*R_planet * v_inf^2 / mu_planet)));
            sby_list(count7).eta_rad       = eta_L;
            sby_list(count7).V_inf_in      = V_inf_M;
            sby_list(count7).V_inf_out     = V_inf_P';
            sby_list(count7).v_inf_mag     = v_inf;
            sby_list(count7).dv_sby_vec    = [0, 0, 0];
            sby_list(count7).dv_sby_mag    = 0;
        end
    end

    cost_DSM = 0;
    n_dsm_leg = dec.DSM(count7);
    dsm_dv_vecs = zeros(n_dsm_leg, 3);
    dsm_dv_mags = zeros(n_dsm_leg, 1);
    dsm_epochs_mjd2000 = zeros(n_dsm_leg, 1);

    cum_days = 0;
    for count9 = 1:n_dsm_leg
        dv_vec = VI(count9+2, 1:3) - VF(count9+1, 1:3);
        dv_mag = norm(dv_vec);
        cost_DSM = cost_DSM + dv_mag;
        dsm_dv_vecs(count9, :) = dv_vec;
        dsm_dv_mags(count9)    = dv_mag;
        cum_days = cum_days + dTOF(count9+1) / 86400;
        dsm_epochs_mjd2000(count9) = dec.MJD2000_nodes(count7) + cum_days;
    end

    cost_Launch = 0;
    if count7 == 1
        cost_Launch = norm(VI(2, 1:3) - VF(1, 1:3));
        if cost_Launch < 1
            traj.infeas_reason = 'Launch delta-v < 1 km/s rejection rule';
            traj.descriptors   = compute_descriptors(traj, campaign_or_data);
            traj = run_consistency_check(traj, X, opts);
            return;
        end
        traj.dv_launch     = cost_Launch;
        traj.launch_dv_vec = VI(2, 1:3) - VF(1, 1:3);
    end

    cost_Arrival = 0;
    if count7 == N_legs
        cost_Arrival = norm(VI(N_orbits, 1:3) - VF(N_orbits-1, 1:3));
        traj.dv_arrival     = cost_Arrival;
        traj.arrival_dv_vec = VI(N_orbits, 1:3) - VF(N_orbits-1, 1:3);
    end

    cost_Sby = 0;
    if count7 ~= 1 && dec.DSM(count7) == 0
        cost_Sby = cost_Sby0;
    end

    cost_L(count7)         = cost_Launch + cost_Arrival + cost_DSM + cost_Sby;
    dv_dsm_per_leg(count7) = cost_DSM;
    dv_sby_per_leg(count7) = cost_Sby;

    sampled_r = [];
    sampled_t = [];
    if opts.sample_points > 0
        dTOF_all = dTOF;
        if dec.DSM(count7) > 0
            dTOF_all(N_orbits-1) = dTOF_FT;
        else
            dTOF_all(2) = TOF_L;
        end
        t_cursor = dec.MJD2000_nodes(count7);
        for arc_i = 1:(N_orbits - 2)
            arc_sec = dTOF_all(arc_i + 1);
            t_grid  = linspace(0, arc_sec, opts.sample_points);
            r_arc   = zeros(opts.sample_points, 3);
            for k_pt = 1:opts.sample_points
                if k_pt == 1
                    r_arc(k_pt, :) = RI(arc_i+1, :);
                else
                    [rt, ~] = propagateKEP(RI(arc_i+1, :)', VI(arc_i+1, :)', t_grid(k_pt), mu_in);
                    r_arc(k_pt, :) = rt';
                end
            end
            sampled_r = [sampled_r; r_arc]; %#ok<AGROW>
            sampled_t = [sampled_t; t_cursor + (t_grid(:)/86400)]; %#ok<AGROW>
            t_cursor  = t_cursor + arc_sec / 86400;
        end
    end

    legs_list(count7).leg_idx            = count7;
    legs_list(count7).from_planet        = dec.planet_m(count7);
    legs_list(count7).to_planet          = dec.planet_m(count7+1);
    legs_list(count7).TOF_days           = dec.TOF(count7);
    legs_list(count7).DSM_count          = n_dsm_leg;
    legs_list(count7).RI                 = RI;
    legs_list(count7).VF                 = VF;
    legs_list(count7).RF                 = RF;
    legs_list(count7).VI                 = VI;
    legs_list(count7).dsm_epochs_mjd2000 = dsm_epochs_mjd2000;
    legs_list(count7).dsm_dv_vecs        = dsm_dv_vecs;
    legs_list(count7).dsm_dv_mags        = dsm_dv_mags;
    legs_list(count7).lambert_tof_sec    = dTOF_FT;
    legs_list(count7).lambert_nsol       = nsol;
    legs_list(count7).lambert_best_idx   = nsol_best;
    legs_list(count7).lambert_revs       = lambert_revs(count7);
    legs_list(count7).lambert_branch     = lambert_branch(count7);
    legs_list(count7).cost_launch        = cost_Launch;
    legs_list(count7).cost_dsm           = cost_DSM;
    legs_list(count7).cost_sby           = cost_Sby;
    legs_list(count7).cost_arrival       = cost_Arrival;
    legs_list(count7).cost_leg           = cost_L(count7);
    legs_list(count7).sampled_r          = sampled_r;
    legs_list(count7).sampled_t          = sampled_t;
end

% 5. Finalize Feasible Trajectory Summary & Compute Full Descriptors
traj.is_feasible    = true;
traj.total_dv       = sum(cost_L);
traj.dv_dsm_total   = sum(dv_dsm_per_leg);
traj.dv_sby_total   = sum(dv_sby_per_leg);
traj.dv_per_leg     = cost_L;
traj.lambert_idx    = lambert_idx;
traj.lambert_revs   = lambert_revs;
traj.lambert_branch = lambert_branch;
traj.lambert_nsol   = lambert_nsol;
traj.legs           = legs_list;
traj.swingbys       = sby_list;
traj.descriptors    = compute_descriptors(traj, campaign_or_data);

% 6. Built-in Consistency Verification against GA_Fitness_MGADSM(X)
traj = run_consistency_check(traj, X, opts);
end

function traj = run_consistency_check(traj, X, opts)
if opts.verify_fitness
    F_exact = GA_Fitness_MGADSM(X);
    traj.fitness_exact  = F_exact;
    traj.fitness_diff   = abs(traj.total_dv - F_exact);
    traj.consistency_ok = (traj.fitness_diff <= opts.tol);
    if ~traj.consistency_ok
        warning('reconstruct_trajectory:ConsistencyMismatch', ...
            'Reconstructed total_dv (%.12f) != GA_Fitness_MGADSM (%.12f), diff = %.3e', ...
            traj.total_dv, F_exact, traj.fitness_diff);
    end
end
end