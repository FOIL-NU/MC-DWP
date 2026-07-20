% cG WZ 260712 v1
% Overlay spectral-precision results obtained using different numbers of
% Monte Carlo trials to show the instability of the centroid method.

clear;
close all;
clc;

%% Data location and fixed parameters

run_id = '260710_1';
data_root = fullfile(projectRoot_v1(), 'results', ...
    'MC-DWP-branch', run_id, 'data');

n_iterations_values = [100, 200, 1000];

background_photons = 15;    % photons.B
lambda = 680;               % spectral.lambda
spectral_width = 20;        % spectral.sigma
bs_split = '5050';
file_number = '001.mat';

N_values = [100, 250, 400, 600, 800, ...
    1000, 1500, 2000, 2750, 3750, 5000];

%% Preallocate spectral-precision results
% Each row corresponds to one value in n_iterations_values.

n_trial_sets = numel(n_iterations_values);
n_points = numel(N_values);

spectral_precision_gaussian = nan(n_trial_sets, n_points);
spectral_precision_centroid = nan(n_trial_sets, n_points);

%% Load results

for j = 1:n_trial_sets

    n_iterations = n_iterations_values(j);

    for i = 1:n_points

        N = N_values(i);

        mat_file = fullfile( ...
            data_root, ...
            sprintf('iter%d', n_iterations), ...
            sprintf('BS%s', bs_split), ...
            sprintf('B%d', background_photons), ...
            sprintf('N%d', N), ...
            sprintf('lambda%d', lambda), ...
            sprintf('width%d', spectral_width), ...
            file_number);

        if ~isfile(mat_file)
            warning('File not found: %s', mat_file);
            continue;
        end

        loaded_data = load(mat_file);

        if isfield(loaded_data, 'outdata')
            outdata = loaded_data.outdata;
        else
            outdata = loaded_data;
        end

        % Gaussian-fitting method
        spectral_precision_gaussian(j,i) = std( ...
            outdata.order1_peak_estd(:,1), 0, 'omitnan');

        % Spectral-centroid method
        spectral_precision_centroid(j,i) = std( ...
            outdata.order1_centroid_estd, 0, 'omitnan');

    end
end

%% Display extracted results

results = table(N_values(:), ...
    spectral_precision_gaussian(1,:).', ...
    spectral_precision_centroid(1,:).', ...
    spectral_precision_gaussian(2,:).', ...
    spectral_precision_centroid(2,:).', ...
    spectral_precision_gaussian(3,:).', ...
    spectral_precision_centroid(3,:).', ...
    'VariableNames', { ...
        'N', ...
        'Gaussian_100Trials_nm', ...
        'Centroid_100Trials_nm', ...
        'Gaussian_200Trials_nm', ...
        'Centroid_200Trials_nm', ...
        'Gaussian_1000Trials_nm', ...
        'Centroid_1000Trials_nm'});

disp(results);

%% Compare stability using two panels

colors = [ ...
    0.85, 0.33, 0.10; ...  % orange: 100 trials
    0.00, 0.45, 0.74; ...  % blue:   200 trials
    0.47, 0.67, 0.19];     % green:  1000 trials

legend_text = compose('%d trials', n_iterations_values);

visuScale = 2;
fontScale = 1.5; 
xsize = 17;    % cm, Nature single column = 89 mm
ysize = 6.22;   % cm, choose based on your layout; max Nature height is 17 cm
setNatureStyle_v1(visuScale, fontScale);
fig = figureNatureStyle_v1(visuScale, xsize, ysize);

t = tiledlayout(1, 2, ...
    'TileSpacing', 'compact', ...
    'Padding', 'compact');

%% Panel (a): Gaussian fitting

ax1 = nexttile;
hold(ax1, 'on');

h = gobjects(n_trial_sets, 1);

for j = 1:n_trial_sets
    h(j) = plot(ax1, N_values, ...
        spectral_precision_gaussian(j,:), ...
        '-o', ...
        'Color', colors(j,:), ...
        'MarkerFaceColor', colors(j,:), ...
        'LineWidth', 1.3, ...
        'MarkerSize', 6);
end

xlabel(ax1, 'No. of emitted photons (N)');
ylabel(ax1, 'Spectral precision (nm)');
title(ax1, 'Gaussian fitting');

xlim(ax1, [0, 5000]);
ylim(ax1, [0, 60]);

box(ax1, 'on');

% text(ax1, -0.15, 1.07, '(a)', 'Units', 'normalized');

%% Panel (b): spectral centroid

ax2 = nexttile;
hold(ax2, 'on');

for j = 1:n_trial_sets
    plot(ax2, N_values, ...
        spectral_precision_centroid(j,:), ...
        '-o', ...
        'Color', colors(j,:), ...
        'MarkerFaceColor', colors(j,:), ...
        'LineWidth', 1.3, ...
        'MarkerSize', 6);
end

xlabel(ax2, 'No. of emitted photons (N)');
ylabel(ax2, 'Spectral precision (nm)');
title(ax2, 'Spectral centroid');

xlim(ax2, [0, 5000]);
ylim(ax2, [0, 60]);

box(ax2, 'on');

% text(ax2, -0.15, 1.07, '(b)', 'Units', 'normalized');

%% One shared legend for trial count

lgd = legend(ax2, h, legend_text, ...
    'Orientation', 'horizontal', ...
    'Box', 'off');

lgd.Layout.Tile = 'south';
