function result = run_short_hgga(campaign, opts)
% RUN_SHORT_HGGA Runs a short-horizon HGGA campaign without fmincon polishing
% and harvests all evaluated feasible individuals (F < feas_threshold) across
% all generations. Includes cluster-safe worker path and global synchronization.
%
% Inputs:
%   campaign - Struct returned by build_campaign(config)
%   opts     - (Optional) struct:
%                .seed              (default: 1)
%                .PopulationSize    (default: 200)
%                .MaxGenerations    (default: 30)
%                .EliteCount        (default: 10)
%                .CrossoverFraction (default: 0.95)
%                .UseParallel       (default: false)
%                .Display           (default: 'off')
%                .feas_threshold    (default: 20)
%                .keep_all_evals    (default: false)

global mu revmax data;

if nargin < 2 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'seed'),              opts.seed              = 1; end
if ~isfield(opts, 'PopulationSize'),    opts.PopulationSize    = 200; end
if ~isfield(opts, 'MaxGenerations'),    opts.MaxGenerations    = 30; end
if ~isfield(opts, 'EliteCount'),        opts.EliteCount        = 10; end
if ~isfield(opts, 'CrossoverFraction'), opts.CrossoverFraction = 0.95; end
if ~isfield(opts, 'UseParallel'),       opts.UseParallel       = false; end
if ~isfield(opts, 'Display'),           opts.Display           = 'off'; end
if ~isfield(opts, 'feas_threshold'),    opts.feas_threshold    = 20; end
if ~isfield(opts, 'keep_all_evals'),    opts.keep_all_evals    = false; end

% 1. Sync Globals in Main Workspace
mu     = campaign.mu;
revmax = campaign.revmax;
data   = campaign.data;

% 2. Sync Paths & Globals on Parallel Workers if UseParallel is enabled
if opts.UseParallel
    pool = gcp('nocreate');
    if isempty(pool)
        pool = parpool();
    end
    root_dir = fileparts(mfilename('fullpath'));
    f_sync = parfevalOnAll(pool, @set_worker_globals, 0, ...
                           campaign.mu, campaign.revmax, campaign.data, root_dir);
    wait(f_sync);
end

% 3. Set Reproducible RNG Seed
rng(opts.seed, 'twister');

% 4. Initialize Harvester Storage in Closure Scope
harvest_X_cells   = {};
harvest_F_cells   = {};
harvest_gen_cells = {};
all_X_cells       = {};
all_F_cells       = {};
all_gen_cells     = {};
gen_counts        = 0;

    function [state, options, optchanged] = harvest_output_fcn(options, state, flag)
        optchanged = false;
        if strcmp(flag, 'init') || strcmp(flag, 'iter')
            pop    = state.Population;
            scores = state.Score(:);
            gen_id = state.Generation;
            gen_counts = gen_counts + 1;

            if opts.keep_all_evals
                all_X_cells{end+1, 1}   = pop;
                all_F_cells{end+1, 1}   = scores;
                all_gen_cells{end+1, 1} = repmat(gen_id, size(pop, 1), 1);
            end

            feas_mask = (scores < opts.feas_threshold);
            if any(feas_mask)
                harvest_X_cells{end+1, 1}   = pop(feas_mask, :);
                harvest_F_cells{end+1, 1}   = scores(feas_mask);
                harvest_gen_cells{end+1, 1} = repmat(gen_id, sum(feas_mask), 1);
            end
        end
    end

% 5. Configure GA Options (HGGA Operators, No fmincon HybridFcn)
ga_opts = optimoptions('ga', ...
    'PopulationSize',      opts.PopulationSize, ...
    'MaxGenerations',      opts.MaxGenerations, ...
    'MaxStallGenerations', opts.MaxGenerations, ...
    'EliteCount',          opts.EliteCount, ...
    'CrossoverFraction',   opts.CrossoverFraction, ...
    'CreationFcn',         @gacreationlinearfeasible, ...
    'FitnessScalingFcn',   @fitscalingprop, ...
    'SelectionFcn',        @selectionroulette, ...
    'CrossoverFcn',        @crossoversinglepoint, ...
    'MutationFcn',         @mutationadaptfeasible, ...
    'HybridFcn',           [], ...
    'UseParallel',         opts.UseParallel, ...
    'Display',             opts.Display, ...
    'OutputFcn',           @harvest_output_fcn);

% 6. Run Short HGGA Campaign
t_start = tic;
[best_X, best_F, exitflag, output] = ga(@GA_Fitness_MGADSM, campaign.N_dv, ...
    [], [], [], [], campaign.LB, campaign.UB, [], ga_opts);
elapsed_sec = toc(t_start);

% 7. Concatenate Harvested Feasible Individuals
if ~isempty(harvest_X_cells)
    harvest_X   = vertcat(harvest_X_cells{:});
    harvest_F   = vertcat(harvest_F_cells{:});
    harvest_gen = vertcat(harvest_gen_cells{:});
else
    harvest_X   = zeros(0, campaign.N_dv);
    harvest_F   = zeros(0, 1);
    harvest_gen = zeros(0, 1);
end

% 8. Package Result Struct
result = struct();
result.best_X           = best_X;
result.best_F           = best_F;
result.exitflag         = exitflag;
result.output           = output;
result.seed             = opts.seed;
result.elapsed_sec      = elapsed_sec;
result.total_evals      = output.funccount;
result.feasible_evals   = size(harvest_X, 1);
result.feasibility_rate = size(harvest_X, 1) / max(1, output.funccount);
result.harvest_X        = harvest_X;
result.harvest_F        = harvest_F;
result.harvest_gen      = harvest_gen;

if opts.keep_all_evals && ~isempty(all_X_cells)
    result.all_X   = vertcat(all_X_cells{:});
    result.all_F   = vertcat(all_F_cells{:});
    result.all_gen = vertcat(all_gen_cells{:});
end
end

function set_worker_globals(mu_val, revmax_val, data_val, root_dir)
% Ensure core/ and lib/ are on each parallel worker's path on cluster nodes
if nargin >= 4 && ~isempty(root_dir)
    addpath(root_dir, fullfile(root_dir, 'core'), fullfile(root_dir, 'lib'));
end
global mu revmax data;
mu     = mu_val;
revmax = revmax_val;
data   = data_val;
end