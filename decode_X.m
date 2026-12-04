function dec = decode_X(X, data_in)
% DECODE_X Decodes a raw HGGA chromosome X into effective physical variables,
% fixed-length padded arrays, and explicit binary masks (1 = active, 0 = hidden).
% Shares the exact decoding logic of GA_Fitness_MGADSM.m.
%
% Inputs:
%   X       - 1 x N_dv raw chromosome vector
%   data_in - (Optional) 30 x N_legs_max data matrix. Uses global data if omitted.

if nargin < 2 || isempty(data_in)
    global data;
    data_in = data;
end

X = X(:)'; % Ensure row vector

% 1. Extract Problem Layout from data_in
Home_planet   = data_in(1,1);
Target_planet = data_in(2,1);
swingby_max   = data_in(3,1);
N_DSM_tot     = data_in(4,1);
swing_nonzero = data_in(5,1);
DSM_1         = data_in(6,1);
DSM_v         = data_in(7,1);
N_legs_max    = swingby_max + 1;

DSM_min       = data_in(8, 1:N_legs_max);
DSM_max       = data_in(9, 1:N_legs_max);
hp_min        = data_in(10,1);
cons_DSM      = data_in(11,1);

L_const       = data_in(12,1);
A_const       = data_in(13,1);
P_const       = data_in(14,1);
S_const       = data_in(15,1);
D_const       = data_in(16,1);
T_const       = data_in(17,1);
DSM_const     = data_in(18,1);

ncdv          = data_in(26,1);
nddv          = data_in(27,1);
tof_max_const = data_in(28,1);

cdv = X(1:ncdv);
ddv = X(ncdv+1:ncdv+nddv);

% 2. Decode Continuous Design Variables (Raw Slots)
if L_const == 1
    jdate_L = cdv(1);
else
    jdate_L = data_in(23,1);
end

if A_const == 1
    jdate_A = cdv(1 + L_const);
else
    jdate_A = data_in(24,1);
end

DV = L_const + A_const;

TOF_v = zeros(1, swingby_max);
if swingby_max > 0
    if T_const == 1
        TOF_v = cdv(DV+1 : DV+swingby_max);
        DV = DV + swingby_max;
    else
        TOF_v = data_in(25, 1:swingby_max);
    end
end

hp_raw = zeros(1, swing_nonzero);
if swing_nonzero > 0
    hp_raw = cdv(DV+1 : DV+swing_nonzero);
    DV = DV + swing_nonzero;
end

eta_raw = zeros(1, swing_nonzero);
if swing_nonzero > 0
    eta_raw = cdv(DV+1 : DV+swing_nonzero);
    DV = DV + swing_nonzero;
end

dsm_loc_raw = zeros(1, N_DSM_tot);
if N_DSM_tot > 0
    dsm_loc_raw = cdv(DV+1 : DV+N_DSM_tot);
    DV = DV + N_DSM_tot;
end

n_imp_slots = DSM_1 + DSM_v;
Delta_v_i_raw = zeros(n_imp_slots, 3);
if n_imp_slots > 0
    Delta_v_flat = cdv(DV+1 : DV + 3*n_imp_slots);
    DV = DV + 3*n_imp_slots;
    idx = 1;
    for count1 = 1:3:(3*n_imp_slots)
        Delta_v_i_raw(idx, 1:3) = Delta_v_flat(count1:count1+2);
        idx = idx + 1;
    end
end

% 3. Decode Discrete Design Variables (with fix())
dv_N = 0;
if S_const == 1
    swingby = fix(ddv(1));
else
    swingby = data_in(19,1);
end
N_legs = swingby + 1;

planet_nF = zeros(1, swingby_max);
if swingby_max > 0
    if P_const == 1
        planet_nF = fix(ddv(1+S_const : swingby_max+S_const));
        dv_N = swingby_max + S_const;
    else
        planet_nF = data_in(20, 1:swingby_max);
    end
end
planet_n = planet_nF(1:swingby);
planet_m = [Home_planet, planet_n, Target_planet];

if DSM_const == 1
    DSM_F = fix(ddv(dv_N+1 : dv_N+1+swingby_max));
    dv_N  = dv_N + 1 + swingby_max;
else
    DSM_F = data_in(21, 1:N_legs_max);
end
DSM = DSM_F(1:N_legs);

if D_const == 1
    dm = fix(ddv(dv_N+1));
else
    dm = data_in(22,1);
end

% 4. Unscale TOFs and Compute Event Dates (Physical Units: Days & MJD2000)
TOF_active_first = TOF_v(1:swingby) * tof_max_const;
TOF_tot_days     = jdate_A - jdate_L;
TOF_last         = TOF_tot_days - sum(TOF_active_first);

TOF = [TOF_active_first, TOF_last]; % 1 x N_legs in days

jdate = zeros(1, N_legs + 1);
jdate(1)   = jdate_L;
jdate(end) = jdate_A;
for cont7 = 2:N_legs
    jdate(cont7) = jdate(cont7-1) + TOF(cont7-1);
end

MJD2000_L     = jdate_L - 2451544.5;
MJD2000_A     = jdate_A - 2451544.5;
MJD2000_nodes = jdate - 2451544.5;

% 5. Build Fixed-Length Padded Vectors & Explicit Masks (1 = active, 0 = hidden)
% 5a. Swing-by Planets & TOFs (length: swingby_max)
planet_padded = zeros(1, swingby_max);
planet_mask   = zeros(1, swingby_max);
TOF_padded    = zeros(1, swingby_max); % Physical days for first swingby_max legs
TOF_mask      = zeros(1, swingby_max);

if swingby > 0
    planet_padded(1:swingby) = planet_n;
    planet_mask(1:swingby)   = 1;
    TOF_padded(1:swingby)    = TOF_active_first;
    TOF_mask(1:swingby)      = 1;
end

% 5b. Leg DSM Counts (length: N_legs_max)
DSM_padded = zeros(1, N_legs_max);
DSM_mask   = zeros(1, N_legs_max);
DSM_padded(1:N_legs) = DSM;
DSM_mask(1:N_legs)   = 1;

% 5c. Swing-by Geometry (hp, eta)
% Per GA_Fitness_MGADSM.m line 345: hp(coun99) and eta(coun99) are consumed
% sequentially each time a swing-by s (1 <= s <= swingby) has DSM(s+1) ~= 0.
hp_padded     = zeros(1, swing_nonzero);
eta_padded    = zeros(1, swing_nonzero);
hp_eta_mask   = zeros(1, swing_nonzero);
hp_by_swingby  = zeros(1, swingby_max);
eta_by_swingby = zeros(1, swingby_max);
unpowered_sby_mask = zeros(1, swingby_max);

coun99 = 0;
for s = 1:swingby
    if DSM(s+1) ~= 0
        coun99 = coun99 + 1;
        hp_padded(coun99)     = hp_raw(coun99);
        eta_padded(coun99)    = eta_raw(coun99);
        hp_eta_mask(coun99)   = 1;
        hp_by_swingby(s)      = hp_raw(coun99);
        eta_by_swingby(s)     = eta_raw(coun99);
        unpowered_sby_mask(s) = 1;
    end
end

% 5d. DSM Epoch Fractions (dsm_loc) and Impulse Vectors (Delta_v_i)
dsm_loc_padded = zeros(1, N_DSM_tot);
dsm_loc_mask   = zeros(1, N_DSM_tot);
Delta_v_padded = zeros(n_imp_slots, 3);
Delta_v_mask   = zeros(n_imp_slots, 3);

leg_dsm_loc = cell(1, N_legs);
leg_Delta_v = cell(1, N_legs);

index2 = 1; % Impulse slot pointer
index3 = 1; % DSM epoch slot pointer

for l = 1:N_legs
    if l == 1
        Ndsm    = DSM(1);
        Ndsmmax = DSM_max(1);
    else
        % Matches GA_Fitness_MGADSM.m exactly: Ndsmmax is NOT clamped at 0
        % there (DSM_max(count7)-1 can go negative and legitimately
        % decrements index2 for a leg with DSM_max==0). The max(0,...)
        % clamp previously here was a no-op under the DSM_max pattern
        % build_campaign.m enforces, but it silently diverged from the
        % original cost function's indexing for any other pattern.
        Ndsm    = max(0, DSM(l) - 1);
        Ndsmmax = max(0, DSM_max(l) - 1); % unclamped — matches GA_Fitness_MGADSM.m's
                                          % index2 pointer arithmetic exactly, including
                                          % the backward shift when DSM_max(l) == 0
    end

    if n_imp_slots > 0 && Ndsm > 0
        active_imp_idx = index2 : (index2 + Ndsm - 1);
        Delta_v_padded(active_imp_idx, :) = Delta_v_i_raw(active_imp_idx, :);
        Delta_v_mask(active_imp_idx, :)   = 1;
        leg_Delta_v{l} = Delta_v_i_raw(active_imp_idx, :);
    else
        leg_Delta_v{l} = zeros(0, 3);
    end
    index2 = index2 + Ndsmmax;

    if N_DSM_tot > 0 && DSM(l) > 0
        active_loc_idx = index3 : (index3 + DSM(l) - 1);
        dsm_loc_padded(active_loc_idx) = dsm_loc_raw(active_loc_idx);
        dsm_loc_mask(active_loc_idx)   = 1;
        leg_dsm_loc{l} = dsm_loc_raw(active_loc_idx);
    else
        leg_dsm_loc{l} = [];
    end
    index3 = index3 + DSM_max(l);
end

% 6. Assemble Unified Flat Effective Vector + Mask (for Archiving & Diffusion)
Delta_v_padded_flat = reshape(Delta_v_padded', 1, []);
Delta_v_mask_flat   = reshape(Delta_v_mask', 1, []);

effective_vec = [MJD2000_L, MJD2000_A, TOF_padded, hp_padded, eta_padded, ...
                 dsm_loc_padded, Delta_v_padded_flat, ...
                 swingby, planet_padded, DSM_padded, dm];

effective_mask = [1, 1, TOF_mask, hp_eta_mask, hp_eta_mask, ...
                  dsm_loc_mask, Delta_v_mask_flat, ...
                  1, planet_mask, DSM_mask, 1];

% 7. Package Output Struct
dec = struct();
dec.raw_X              = X;
dec.Home_planet        = Home_planet;
dec.Target_planet      = Target_planet;
dec.swingby            = swingby;
dec.N_legs             = N_legs;
dec.planet_n           = planet_n;
dec.planet_m           = planet_m;
dec.DSM                = DSM;
dec.dm                 = dm;
dec.jdate_L            = jdate_L;
dec.jdate_A            = jdate_A;
dec.jdate              = jdate;
dec.MJD2000_L          = MJD2000_L;
dec.MJD2000_A          = MJD2000_A;
dec.MJD2000_nodes      = MJD2000_nodes;
dec.TOF                = TOF;
dec.TOF_tot_days       = TOF_tot_days;
dec.TOF_last           = TOF_last;
dec.leg_dsm_loc        = leg_dsm_loc;
dec.leg_Delta_v        = leg_Delta_v;

% Padded representations + masks
dec.planet_padded      = planet_padded;
dec.planet_mask        = planet_mask;
dec.DSM_padded         = DSM_padded;
dec.DSM_mask           = DSM_mask;
dec.TOF_padded         = TOF_padded;
dec.TOF_mask           = TOF_mask;
dec.hp_padded          = hp_padded;
dec.eta_padded         = eta_padded;
dec.hp_eta_mask        = hp_eta_mask;
dec.hp_by_swingby      = hp_by_swingby;
dec.eta_by_swingby     = eta_by_swingby;
dec.unpowered_sby_mask = unpowered_sby_mask;
dec.dsm_loc_padded     = dsm_loc_padded;
dec.dsm_loc_mask       = dsm_loc_mask;
dec.Delta_v_padded     = Delta_v_padded;
dec.Delta_v_mask       = Delta_v_mask;
dec.effective_vec      = effective_vec;
dec.effective_mask     = effective_mask;

% Raw decoded arrays (needed by reconstruct_trajectory for 1:1 loop structure)
dec.hp_raw             = hp_raw;
dec.eta_raw            = eta_raw;
dec.dsm_loc_raw        = dsm_loc_raw;
dec.Delta_v_i_raw      = Delta_v_i_raw;
dec.hp_min             = hp_min;
dec.cons_DSM           = cons_DSM;
end