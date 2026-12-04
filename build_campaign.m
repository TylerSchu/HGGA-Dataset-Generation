function campaign = build_campaign(config)
% BUILD_CAMPAIGN Builds LB, UB, N_dv, data matrix, and sets globals from a config struct.
% Usage:
%   camp = build_campaign('EVM_ESA');      % Load preset config by name and build campaign
%   camp = build_campaign(config);         % Build from a custom config struct
%
% CHANGELOG (this revision):
%   - Added campaign.effective_scale: a per-column physical-units scale
%     vector matching the layout of decode_X's effective_vec
%     ([MJD2000_L, MJD2000_A, TOF_padded, hp_padded, eta_padded,
%       dsm_loc_padded, Delta_v_padded_flat, swingby, planet_padded,
%       DSM_padded, dm]). This replaces the previous (unused, and
%       dimensionally wrong) scale_span computed from raw-X LB/UB inside
%       archive_insert.m. archive_insert.m now uses this field to
%       normalize distances before any crowding/duplicate comparison.
%   - Added campaign.tof_tot_range: the feasible range of total mission
%     duration (jdate_A - jdate_L) implied by the launch/arrival windows,
%     used by archive_stats.m to size the QD coverage denominator.

global mu revmax data;

% Allow loading presets by string name for easy testing
if ischar(config) || isstring(config)
    config = get_mission_preset(char(config));
end

% Constants and Globals
if isfield(config, 'mu')
    mu = config.mu;
else
    mu = 1.32712428e+11; % Sun gravitational constant (km^3/s^2)
end

if isfield(config, 'revmax')
    revmax = config.revmax;
else
    revmax = 5;
end

Home_planet   = config.Home_planet;
Target_planet = config.Target_planet;

% Launch and Arrival Windows (accept either [year, month, day] or direct jdate)
if isfield(config, 'jdate_L_i')
    jdate_L_i = config.jdate_L_i;
    jdate_L_f = config.jdate_L_f;
else
    % Note: lib/julian.m takes (month, day, year)
    jdate_L_i = julian(config.launch_from(2), config.launch_from(3), config.launch_from(1));
    jdate_L_f = julian(config.launch_to(2),   config.launch_to(3),   config.launch_to(1));
end

if isfield(config, 'jdate_A_i')
    jdate_A_i = config.jdate_A_i;
    jdate_A_f = config.jdate_A_f;
else
    jdate_A_i = julian(config.arrival_from(2), config.arrival_from(3), config.arrival_from(1));
    jdate_A_f = julian(config.arrival_to(2),   config.arrival_to(3),   config.arrival_to(1));
end

% Discrete Limits: Swing-bys, Planets, DSMs, Direction
swingby_min = config.swingby_min;
swingby_max = config.swingby_max;
N_legs_min  = swingby_min + 1;
N_legs_max  = swingby_max + 1;

if swingby_max > 0
    planet_min = config.planet_min(1:swingby_max);
    planet_max = config.planet_max(1:swingby_max);
else
    planet_min = [];
    planet_max = [];
end

DSM_min = config.DSM_min(1:N_legs_max);
DSM_max = config.DSM_max(1:N_legs_max);

% Guardrail against the [1 0 2] DSM_max indexing bug documented in Section 8 of manual
seen_zero_dsm = false;
for l = 1:N_legs_max
    if DSM_max(l) == 0
        seen_zero_dsm = true;
    elseif seen_zero_dsm && DSM_max(l) > 1
        error('build_campaign:InvalidDSMPattern', ...
            'Invalid DSM_max pattern [%s]: a leg with DSM_max > 1 cannot follow a leg with DSM_max == 0.', ...
            num2str(DSM_max));
    end
end

cons_DSM = 1;
if max(DSM_max) == 0
    cons_DSM = 0;
end

leg_zero = 0;
for ct5 = 2:N_legs_max
    if DSM_max(ct5) == 0
        leg_zero = leg_zero + 1;
    end
end
swing_nonzero = N_legs_max - leg_zero - 1;

N_DSM_tot = sum(DSM_max);

dm_min = config.dm_min;
dm_max = config.dm_max;

% Continuous Limits: TOF, Delta_v, eta, hp, dsm_loc
if swingby_max > 0
    TOF_i_V_x = config.TOF_min_days(1:swingby_max);
    TOF_f_V_x = config.TOF_max_days(1:swingby_max);
else
    TOF_i_V_x = [];
    TOF_f_V_x = [];
end

if isfield(config, 'tof_scale_divisor') && ~isempty(config.tof_scale_divisor)
    tof_max_const = max(config.TOF_max_days) / config.tof_scale_divisor;
elseif ~isempty(TOF_f_V_x)
    tof_max_const = max(TOF_f_V_x) / 5;
else
    tof_max_const = 100;
end

if swingby_max > 0
    TOF_i = TOF_i_V_x / tof_max_const;
    TOF_f = TOF_f_V_x / tof_max_const;
else
    TOF_i = [];
    TOF_f = [];
end

Delta_v_min = config.Delta_v_min;
Delta_v_max = config.Delta_v_max;
eta_min     = config.eta_min;
eta_max     = config.eta_max;
hp_min      = config.hp_min;
hp_max      = config.hp_max;

if isfield(config, 'dsm_loc_min') && length(config.dsm_loc_min) >= N_DSM_tot
    dsm_loc_min = cons_DSM * config.dsm_loc_min(1:N_DSM_tot);
    dsm_loc_max = cons_DSM * config.dsm_loc_max(1:N_DSM_tot);
else
    dsm_loc_min = cons_DSM * 0.1 * ones(1, N_DSM_tot);
    dsm_loc_max = cons_DSM * 0.9 * ones(1, N_DSM_tot);
end

% Helper Parameters & *_const Flags (1 = free in X, 0 = fixed in data)
if DSM_max(1) == 0
    DSM_1 = 0;
else
    DSM_1 = 1;
end

DSM_max_v = DSM_max;
for c2 = 1:N_legs_max
    if DSM_max_v(c2) == 0
        DSM_max_v(c2) = 1;
    end
end
DSM_v = sum(DSM_max_v - 1);

L_const   = double(jdate_L_i ~= jdate_L_f);
A_const   = double(jdate_A_i ~= jdate_A_f);
P_const   = double(~isequal(planet_min, planet_max));
S_const   = double(swingby_min ~= swingby_max);
D_const   = double(dm_min ~= dm_max);
T_const   = double(~isequal(TOF_i, TOF_f));
DSM_const = double(~isequal(DSM_min, DSM_max));

% Build the 30 x N_legs_max data Matrix
data = zeros(30, N_legs_max);
data(1,1)  = Home_planet;
data(2,1)  = Target_planet;
data(3,1)  = swingby_max;
data(4,1)  = N_DSM_tot;
data(5,1)  = swing_nonzero;
data(6,1)  = DSM_1;
data(7,1)  = DSM_v;
data(8,1:N_legs_max) = DSM_min;
data(9,1:N_legs_max) = DSM_max;
data(10,1) = hp_min;
data(11,1) = cons_DSM;
data(12,1) = L_const;
data(13,1) = A_const;
data(14,1) = P_const;
data(15,1) = S_const;
data(16,1) = D_const;
data(17,1) = T_const;
data(18,1) = DSM_const;

% Discrete Design Variables & Standardized +0.99999 Upper Bound
int_pad = 0.99999; % Standardized across all missions (fixes Cassini +0.9 bias)
nddv = (DSM_const)*(swingby_max+1) + S_const + P_const*swingby_max + D_const;

limddv_up = [];
limddv_dn = [];

if S_const == 1
    limddv_up = [limddv_up, swingby_max + int_pad];
    limddv_dn = [limddv_dn, swingby_min];
else
    data(19,1) = swingby_min;
end

if P_const == 1
    limddv_up = [limddv_up, planet_max + int_pad];
    limddv_dn = [limddv_dn, planet_min];
else
    if swingby_max > 0
        data(20,1:swingby_max) = planet_min;
    end
end

if DSM_const == 1
    limddv_up = [limddv_up, DSM_max + int_pad];
    limddv_dn = [limddv_dn, DSM_min];
else
    data(21,1:N_legs_max) = DSM_min;
end

if D_const == 1
    limddv_up = [limddv_up, dm_max + int_pad];
    limddv_dn = [limddv_dn, dm_min];
else
    data(22,1) = dm_min;
end

% Continuous Design Variables
ncdv = L_const + A_const + T_const*(swingby_max) + N_DSM_tot + 3*(DSM_1+DSM_v) + 2*swing_nonzero;

limcdv_up = [];
limcdv_dn = [];

if L_const == 1
    limcdv_up = [jdate_L_f];
    limcdv_dn = [jdate_L_i];
else
    data(23,1) = jdate_L_i;
end

if A_const == 1
    limcdv_up = [limcdv_up, jdate_A_f];
    limcdv_dn = [limcdv_dn, jdate_A_i];
else
    data(24,1) = jdate_A_i;
end

if T_const == 1
    limcdv_up = [limcdv_up, TOF_f];
    limcdv_dn = [limcdv_dn, TOF_i];
else
    if swingby_max > 0
        data(25,1:swingby_max) = TOF_i;
    end
end

if swing_nonzero > 0
    limcdv_up = [limcdv_up, hp_max * ones(1, swing_nonzero)];
    limcdv_dn = [limcdv_dn, hp_min * ones(1, swing_nonzero)];
    limcdv_up = [limcdv_up, eta_max * ones(1, swing_nonzero)];
    limcdv_dn = [limcdv_dn, eta_min * ones(1, swing_nonzero)];
end

limcdv_up = [limcdv_up, dsm_loc_max];
limcdv_dn = [limcdv_dn, dsm_loc_min];

if (DSM_1 + DSM_v) > 0
    limcdv_up = [limcdv_up, Delta_v_max * ones(1, 3*(DSM_1+DSM_v))];
    limcdv_dn = [limcdv_dn, Delta_v_min * ones(1, 3*(DSM_1+DSM_v))];
end

data(26,1) = ncdv;
data(27,1) = nddv;
data(28,1) = tof_max_const;

LB = [limcdv_dn, limddv_dn]';
UB = [limcdv_up, limddv_up]';
N_dv = ncdv + nddv;

%% Effective-vector scale vector (NEW) for normalized archive distances
% Matches the column layout of decode_X's effective_vec exactly:
%   [MJD2000_L, MJD2000_A, TOF_padded, hp_padded, eta_padded, dsm_loc_padded,
%    Delta_v_padded_flat, swingby, planet_padded, DSM_padded, dm]
% Each block's scale is the physical span over which that quantity can
% vary in THIS campaign, so that (difference / scale) is dimensionless
% and comparable across blocks of very different native units (days,
% planet radii, radians, km/s, integer IDs).
date_L_span = max(1, jdate_L_f - jdate_L_i);
date_A_span = max(1, jdate_A_f - jdate_A_i);

if swingby_max > 0
    tof_span = max(1, max(TOF_f_V_x) - min(TOF_i_V_x));
else
    tof_span = 1;
end

hp_span  = max(1e-6, hp_max - hp_min);
eta_span = max(1e-6, eta_max - eta_min);
dv_span  = max(1e-6, Delta_v_max - Delta_v_min);

n_imp_slots = DSM_1 + DSM_v;
n_int_slots = 1 + swingby_max + N_legs_max + 1; % swingby + planet_padded + DSM_padded + dm

effective_scale = [date_L_span, date_A_span, ...
    tof_span  * ones(1, swingby_max), ...
    hp_span   * ones(1, swing_nonzero), ...
    eta_span  * ones(1, swing_nonzero), ...
    ones(1, N_DSM_tot), ...               % dsm_loc already lives in [0,1]
    dv_span   * ones(1, 3*n_imp_slots), ...
    ones(1, n_int_slots)];                % discrete slots: exact-match scale

% Feasible range of total mission duration (days), used by archive_stats.m
% to size the TOF-bin axis of the QD coverage grid for this campaign.
tof_tot_range = [jdate_A_i - jdate_L_f, jdate_A_f - jdate_L_i];

% Package Output Struct
campaign = struct();
campaign.config          = config;
campaign.LB              = LB;
campaign.UB              = UB;
campaign.N_dv            = N_dv;
campaign.ncdv            = ncdv;
campaign.nddv            = nddv;
campaign.data            = data;
campaign.mu              = mu;
campaign.revmax          = revmax;
campaign.tof_max_const   = tof_max_const;
campaign.jdate_L_range   = [jdate_L_i, jdate_L_f];
campaign.jdate_A_range   = [jdate_A_i, jdate_A_f];
campaign.MJD2000_L       = [jdate_L_i, jdate_L_f] - 2451544.5;
campaign.MJD2000_A       = [jdate_A_i, jdate_A_f] - 2451544.5;
campaign.effective_scale = effective_scale;
campaign.tof_tot_range   = tof_tot_range;
end

%% Helper: Exact Presets from All 9 Existing Mission Scripts
function cfg = get_mission_preset(name)
cfg = struct();
cfg.name   = name;
cfg.mu     = 1.32712428e+11;
cfg.revmax = 5;

switch upper(name)
    case {'EVM', 'EVM_ESA'}
        % missions/EVM/GA_Run_MGADSM_EVM.m
        cfg.Home_planet   = 3; cfg.Target_planet = 4;
        cfg.launch_from   = [2004, 6, 1]; cfg.launch_to  = [2004, 7, 1];
        cfg.arrival_from  = [2005, 5, 1]; cfg.arrival_to = [2005, 6, 1];
        cfg.swingby_min   = 0; cfg.swingby_max = 2;
        cfg.TOF_min_days  = [150, 100, 40];
        cfg.TOF_max_days  = [170, 200, 300];
        cfg.tof_scale_divisor = 5;
        cfg.planet_min    = [1, 1]; cfg.planet_max = [2, 2];
        cfg.DSM_min       = [0, 0, 0]; cfg.DSM_max = [2, 2, 2];
        cfg.dsm_loc_min   = [0.4, 0.1, 0.1, 0.1, 0.1, 0];
        cfg.dsm_loc_max   = [0.6, 0.9, 0.9, 0.9, 0.9, 1];
        cfg.Delta_v_min   = -5; cfg.Delta_v_max = 5;
        cfg.eta_min       = 0;  cfg.eta_max     = 2*pi;
        cfg.hp_min        = 0.1; cfg.hp_max     = 2;
        cfg.dm_min        = 0;   cfg.dm_max     = 1;

    case 'CASSINI_ESA'
        % missions/Cassini/GA_Run_MGADSM_Cassini_ESA.m
        cfg.Home_planet   = 3; cfg.Target_planet = 6;
        cfg.launch_from   = [1997, 11, 14]; cfg.launch_to  = [1997, 11, 15];
        cfg.arrival_from  = [2007, 3, 23];  cfg.arrival_to = [2007, 3, 24];
        cfg.swingby_min   = 2; cfg.swingby_max = 4;
        cfg.TOF_min_days  = [100, 30, 30, 30, 30, 30];
        cfg.TOF_max_days  = [400, 500, 500, 500, 500, 500];
        cfg.tof_scale_divisor = 6;
        cfg.planet_min    = [2, 2, 2, 4]; cfg.planet_max = [4, 4, 4, 5];
        cfg.DSM_min       = [0, 0, 0, 0, 0]; cfg.DSM_max = [2, 1, 0, 0, 0];
        cfg.dsm_loc_min   = [0.1, 0.1, 0.1];
        cfg.dsm_loc_max   = [0.9, 0.9, 0.9];
        cfg.Delta_v_min   = -4; cfg.Delta_v_max = 4;
        cfg.eta_min       = -pi/2; cfg.eta_max  = 1.5*pi;
        cfg.hp_min        = 0.1; cfg.hp_max     = 3;
        cfg.dm_min        = 0;   cfg.dm_max     = 1;

    case 'CASSINI_OSSAMA'
        % missions/Cassini/GA_Run_MGADSM_Cassini_ossama.m
        cfg.Home_planet   = 3; cfg.Target_planet = 6;
        cfg.launch_from   = [1997, 10, 14]; cfg.launch_to  = [1997, 11, 15];
        cfg.arrival_from  = [2007, 1, 1];   cfg.arrival_to = [2007, 5, 30];
        cfg.swingby_min   = 1; cfg.swingby_max = 5;
        cfg.TOF_min_days  = [100, 30, 30, 30, 30, 30];
        cfg.TOF_max_days  = [400, 500, 500, 500, 500, 500];
        cfg.tof_scale_divisor = 6;
        cfg.planet_min    = [2, 2, 2, 4, 4]; cfg.planet_max = [4, 4, 4, 5, 5];
        cfg.DSM_min       = zeros(1, 6);     cfg.DSM_max    = [2, 1, 1, 1, 1, 1];
        cfg.dsm_loc_min   = [0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0];
        cfg.dsm_loc_max   = [0.9, 0.9, 0.9, 0.9, 0.9, 0.9, 1];
        cfg.Delta_v_min   = -4; cfg.Delta_v_max = 4;
        cfg.eta_min       = -pi/2; cfg.eta_max  = 1.5*pi;
        cfg.hp_min        = 0.1; cfg.hp_max     = 3;
        cfg.dm_min        = 0;   cfg.dm_max     = 1;

    case 'EVEEJ_OSSAMA'
        % missions/Jupiter/GA_Run_MGADSM_EVEEJ_ossama.m
        cfg.Home_planet   = 3; cfg.Target_planet = 5;
        cfg.launch_from   = [2018, 2, 1]; cfg.launch_to  = [2018, 2, 28];
        cfg.arrival_from  = [2026, 1, 1]; cfg.arrival_to = [2026, 6, 30];
        cfg.swingby_min   = 2; cfg.swingby_max = 4;
        cfg.TOF_min_days  = [200, 200, 200, 200, 200];
        cfg.TOF_max_days  = [1100, 1100, 1100, 1100, 1100];
        cfg.tof_scale_divisor = 6;
        cfg.planet_min    = [2, 2, 2, 2]; cfg.planet_max = [4, 4, 4, 4];
        cfg.DSM_min       = zeros(1, 5);  cfg.DSM_max    = zeros(1, 5);
        cfg.Delta_v_min   = -6; cfg.Delta_v_max = 8;
        cfg.eta_min       = 0;  cfg.eta_max     = 2*pi;
        cfg.hp_min        = 0.1; cfg.hp_max     = 10;
        cfg.dm_min        = 1;   cfg.dm_max     = 1;

    case 'EVEEJ_OSSAMA_DSM'
        % missions/Jupiter/GA_Run_MGADSM_EVEEJ_ossama_DSM.m
        cfg.Home_planet   = 3; cfg.Target_planet = 5;
        cfg.launch_from   = [2018, 2, 20]; cfg.launch_to  = [2018, 2, 24];
        cfg.arrival_from  = [2026, 2, 1];  cfg.arrival_to = [2026, 2, 28];
        cfg.swingby_min   = 3; cfg.swingby_max = 3;
        cfg.TOF_min_days  = [350, 700, 800, 850, 200];
        cfg.TOF_max_days  = [450, 800, 900, 950, 1100];
        cfg.tof_scale_divisor = 6;
        cfg.planet_min    = [2, 3, 3]; cfg.planet_max = [2, 3, 3];
        cfg.DSM_min       = [1, 0, 0, 0]; cfg.DSM_max = [2, 2, 2, 2];
        cfg.dsm_loc_min   = [0.1, 0.1, 0.1, 0.1, 0.1, 0, 0, 0];
        cfg.dsm_loc_max   = [0.9, 0.9, 0.9, 0.9, 0.9, 1, 1, 1];
        cfg.Delta_v_min   = -6; cfg.Delta_v_max = 8;
        cfg.eta_min       = 0;  cfg.eta_max     = 2*pi;
        cfg.hp_min        = 0.1; cfg.hp_max     = 8;
        cfg.dm_min        = 1;   cfg.dm_max     = 1;

    case 'EVEJ_ESA'
        % missions/Jupiter/GA_Run_MGADSM_EVEJ_ESA.m
        cfg.Home_planet   = 3; cfg.Target_planet = 5;
        cfg.launch_from   = [2016, 1, 1]; cfg.launch_to  = [2016, 12, 31];
        cfg.arrival_from  = [2021, 9, 1]; cfg.arrival_to = [2021, 9, 30];
        cfg.swingby_min   = 2; cfg.swingby_max = 2;
        cfg.TOF_min_days  = [100, 100, 100, 100, 100];
        cfg.TOF_max_days  = [1000, 1000, 1000, 1000, 1000];
        cfg.tof_scale_divisor = 6;
        cfg.planet_min    = [2, 2]; cfg.planet_max = [4, 4];
        cfg.DSM_min       = zeros(1, 3); cfg.DSM_max = zeros(1, 3);
        cfg.Delta_v_min   = -6; cfg.Delta_v_max = 8;
        cfg.eta_min       = 0;  cfg.eta_max     = 2*pi;
        cfg.hp_min        = 0.1; cfg.hp_max     = 10;
        cfg.dm_min        = 0;   cfg.dm_max     = 1;

    case 'EVEJ_OSSAMA'
        % missions/Jupiter/GA_Run_MGADSM_EVEJ_ossama.m
        cfg.Home_planet   = 3; cfg.Target_planet = 5;
        cfg.launch_from   = [2016, 1, 1]; cfg.launch_to  = [2016, 12, 31];
        cfg.arrival_from  = [2021, 9, 1]; cfg.arrival_to = [2021, 9, 30];
        cfg.swingby_min   = 1; cfg.swingby_max = 4;
        cfg.TOF_min_days  = [200, 200, 200, 200, 200];
        cfg.TOF_max_days  = [1100, 1100, 1100, 1100, 1100];
        cfg.tof_scale_divisor = 6;
        cfg.planet_min    = [2, 2, 2, 2]; cfg.planet_max = [4, 4, 4, 4];
        cfg.DSM_min       = zeros(1, 5);  cfg.DSM_max    = zeros(1, 5);
        cfg.Delta_v_min   = -6; cfg.Delta_v_max = 8;
        cfg.eta_min       = 0;  cfg.eta_max     = 2*pi;
        cfg.hp_min        = 0.1; cfg.hp_max     = 10;
        cfg.dm_min        = 0;   cfg.dm_max     = 1;

    case 'EVEJ_OSSAMA_DSM'
        % missions/Jupiter/GA_Run_MGADSM_EVEJ_ossama_DSM.m
        cfg.Home_planet   = 3; cfg.Target_planet = 5;
        cfg.launch_from   = [2016, 9, 15]; cfg.launch_to  = [2016, 10, 15];
        cfg.arrival_from  = [2021, 9, 1];  cfg.arrival_to = [2021, 9, 30];
        cfg.swingby_min   = 2; cfg.swingby_max = 2;
        cfg.TOF_min_days  = [300, 500, 200, 200, 200];
        cfg.TOF_max_days  = [400, 600, 1100, 1100, 1100];
        cfg.tof_scale_divisor = 6;
        cfg.planet_min    = [2, 3]; cfg.planet_max = [2, 3];
        cfg.DSM_min       = [0, 0, 0]; cfg.DSM_max = [2, 2, 2];
        cfg.dsm_loc_min   = [0.1, 0.1, 0.1, 0.1, 0.1, 0];
        cfg.dsm_loc_max   = [0.9, 0.9, 0.9, 0.9, 0.9, 1];
        cfg.Delta_v_min   = -6; cfg.Delta_v_max = 8;
        cfg.eta_min       = 0;  cfg.eta_max     = 2*pi;
        cfg.hp_min        = 0.1; cfg.hp_max     = 8;
        cfg.dm_min        = 1;   cfg.dm_max     = 1;

    case 'MESSENGER_ESA'
        % missions/Messenger/GA_Run_MGADSM_Messenger_ESA.m
        cfg.Home_planet   = 3; cfg.Target_planet = 1;
        cfg.launch_from   = [2004, 8, 2];  cfg.launch_to  = [2004, 8, 2];
        cfg.arrival_from  = [2008, 1, 14]; cfg.arrival_to = [2008, 1, 14];
        cfg.swingby_min   = 3; cfg.swingby_max = 3;
        cfg.TOF_min_days  = [365, 100, 190];
        cfg.TOF_max_days  = [366, 150, 195];
        cfg.tof_scale_divisor = 6;
        cfg.planet_min    = [3, 2, 2]; cfg.planet_max = [3, 2, 2];
        cfg.DSM_min       = [1, 0, 0, 0]; cfg.DSM_max = [1, 0, 0, 0];
        cfg.dsm_loc_min   = [0.1];
        cfg.dsm_loc_max   = [0.9];
        cfg.Delta_v_min   = -5; cfg.Delta_v_max = 5;
        cfg.eta_min       = 0;  cfg.eta_max     = 2*pi;
        cfg.hp_min        = 0.1; cfg.hp_max     = 2;
        cfg.dm_min        = 0;   cfg.dm_max     = 0;

    otherwise
        error('Unknown preset mission name: %s', name);
end
end