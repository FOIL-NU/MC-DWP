% cG WZ 260712 v1
% S2. reproduce Fig. 4 by comparing BS3070 and BS5050 data.
% Only Gaussian fitting is considered for spectral precision.

clear;
close all;
clc;

%% Data location and fixed parameters

run_id = '260710_1';
data_root = fullfile(projectRoot_v1(), 'results', ...
    'MC-DWP-branch', run_id, 'data');

n_iterations = 1000;
file_number = '001.mat';
bs_values = {'7030', '5050'}; % '3070', '5050'
n_bs = numel(bs_values);

% Fixed simulation parameters used when they are not being swept.
N_fixed = 700;
B_fixed = 15;
lambda_fixed = 680;
sigma_fixed = 20;

% Sweep values used in the corresponding S1 scripts.
N_values = [100, 250, 400, 600, 800, ...
    1000, 1500, 2000, 2750, 3750, 5000];
B_values = 0:5:50;
lambda_values = 500:25:750;
fwhm_values = 10:10:80;
sigma_values = fwhm_values ./ 2.355;

%% Preallocate results
% Rows correspond to BS3070 and BS5050, respectively.

loc_N = nan(n_bs, numel(N_values));
spec_N = nan(n_bs, numel(N_values));

loc_B = nan(n_bs, numel(B_values));
spec_B = nan(n_bs, numel(B_values));

loc_lambda = nan(n_bs, numel(lambda_values));
spec_lambda = nan(n_bs, numel(lambda_values));

loc_fwhm = nan(n_bs, numel(fwhm_values));
spec_fwhm = nan(n_bs, numel(fwhm_values));

%% Load photon-number sweep: Fig. 4(a,e)

for ibs = 1:n_bs
    for i = 1:numel(N_values)
        outdata = load_outdata(data_root, n_iterations, ...
            bs_values{ibs}, B_fixed, N_values(i), lambda_fixed, ...
            sigma_fixed, file_number);

        if isempty(outdata)
            continue;
        end

        loc_N(ibs,i) = outdata.order0_loc_prec;
        spec_N(ibs,i) = std( ...
            outdata.order1_peak_estd(:,1), 0, 'omitnan');
    end
end

%% Load background sweep: Fig. 4(b,f)

for ibs = 1:n_bs
    for i = 1:numel(B_values)
        outdata = load_outdata(data_root, n_iterations, ...
            bs_values{ibs}, B_values(i), N_fixed, lambda_fixed, ...
            sigma_fixed, file_number);

        if isempty(outdata)
            continue;
        end

        loc_B(ibs,i) = outdata.order0_loc_prec;
        spec_B(ibs,i) = std( ...
            outdata.order1_peak_estd(:,1), 0, 'omitnan');
    end
end

%% Load spectral-peak sweep: Fig. 4(c,g)

for ibs = 1:n_bs
    for i = 1:numel(lambda_values)
        outdata = load_outdata(data_root, n_iterations, ...
            bs_values{ibs}, B_fixed, N_fixed, lambda_values(i), ...
            sigma_fixed, file_number);

        if isempty(outdata)
            continue;
        end

        loc_lambda(ibs,i) = outdata.order0_loc_prec;
        spec_lambda(ibs,i) = std( ...
            outdata.order1_peak_estd(:,1), 0, 'omitnan');
    end
end

%% Load spectral-FWHM sweep: Fig. 4(d,h)

for ibs = 1:n_bs
    for i = 1:numel(fwhm_values)
        % checksavefile stores the spectral sigma using a rounded integer.
        width_folder_value = round(sigma_values(i));

        outdata = load_outdata(data_root, n_iterations, ...
            bs_values{ibs}, B_fixed, N_fixed, lambda_fixed, ...
            width_folder_value, file_number);

        if isempty(outdata)
            continue;
        end

        loc_fwhm(ibs,i) = outdata.order0_loc_prec;
        spec_fwhm(ibs,i) = std( ...
            outdata.order1_peak_estd(:,1), 0, 'omitnan');
    end
end

%% Display extracted results

results_N = make_results_table(N_values, loc_N, spec_N, ...
    'EmittedPhotons');
results_B = make_results_table(B_values, loc_B, spec_B, ...
    'BackgroundPhotonsPerPixel');
results_lambda = make_results_table(lambda_values, ...
    loc_lambda, spec_lambda, 'SpectralPeak_nm');
results_fwhm = make_results_table(fwhm_values, ...
    loc_fwhm, spec_fwhm, 'SpectralFWHM_nm');

disp('Photon-number sweep:');
disp(results_N);
disp('Background sweep:');
disp(results_B);
disp('Spectral-peak sweep:');
disp(results_lambda);
disp('Spectral-FWHM sweep:');
disp(results_fwhm);

%% Reproduce Fig. 4

orange = [0.88, 0.31, 0.16];
blue = [0.30, 0.45, 0.82];

fig = figure('Color', 'white', 'Position', [100, 60, 1300, 1050]);
t = tiledlayout(fig, 3, 3, ...
    'TileSpacing', 'compact', 'Padding', 'compact');

% (a) Localization precision versus emitted photons
ax = nexttile(t, 1);
plot_pair(ax, N_values, loc_N, orange, blue);
xlabel(ax, 'No. of emitted photons (N)');
ylabel(ax, 'Localization precision (nm)');
xlim(ax, [0, 5000]);
ylim(ax, [0, 40]);
panel_label(ax, '(a)');

% (b) Localization precision versus background photons
ax = nexttile(t, 2);
plot_pair(ax, B_values, loc_B, orange, blue);
xlabel(ax, 'Background photons per pixel (b_{bg})');
ylabel(ax, 'Localization precision (nm)');
xlim(ax, [0, 50]);
ylim(ax, [0, 40]);
panel_label(ax, '(b)');

% (c) Localization precision versus spectral peak
ax = nexttile(t, 3);
plot_pair(ax, lambda_values, loc_lambda, orange, blue);
xlabel(ax, 'Spectral peak (\mu_\lambda)');
ylabel(ax, 'Localization precision (nm)');
xlim(ax, [500, 750]);
ylim(ax, [0, 20]);
panel_label(ax, '(c)');

% (d) Localization precision versus spectral FWHM
ax = nexttile(t, 4);
plot_pair(ax, fwhm_values, loc_fwhm, orange, blue);
xlabel(ax, 'Spectral FWHM (\sigma_\lambda)');
ylabel(ax, 'Localization precision (nm)');
xlim(ax, [0, 80]);
ylim(ax, [0, 40]);
panel_label(ax, '(d)');

% (e) Spectral precision versus emitted photons
ax = nexttile(t, 5);
plot_pair(ax, N_values, spec_N, orange, blue);
xlabel(ax, 'No. of emitted photons (N)');
ylabel(ax, 'Spectral precision (nm)');
xlim(ax, [0, 5000]);
ylim(ax, [0, 10]);
panel_label(ax, '(e)');

% (f) Spectral precision versus background photons
ax = nexttile(t, 6);
plot_pair(ax, B_values, spec_B, orange, blue);
xlabel(ax, 'Background photons per pixel (b_{bg})');
ylabel(ax, 'Spectral precision (nm)');
xlim(ax, [0, 50]);
ylim(ax, [0, 10]);
panel_label(ax, '(f)');

% (g) Spectral precision versus spectral peak
ax = nexttile(t, 7);
plot_pair(ax, lambda_values, spec_lambda, orange, blue);
xlabel(ax, 'Spectral peak (\mu_\lambda)');
ylabel(ax, 'Spectral precision (nm)');
xlim(ax, [500, 750]);
ylim(ax, [0, 5]);
panel_label(ax, '(g)');

% (h) Spectral precision versus spectral FWHM
ax = nexttile(t, 8);
plot_pair(ax, fwhm_values, spec_fwhm, orange, blue);
xlabel(ax, 'Spectral FWHM (\sigma_\lambda)');
ylabel(ax, 'Spectral precision (nm)');
xlim(ax, [0, 80]);
ylim(ax, [0, 10]);
panel_label(ax, '(h)');

% Legend in the ninth tile
ax_legend = nexttile(t, 9);
hold(ax_legend, 'on');
h3070 = plot(ax_legend, nan, nan, '-o', ...
    'Color', orange, 'MarkerFaceColor', orange, ...
    'LineWidth', 1.2, 'MarkerSize', 6);
h5050 = plot(ax_legend, nan, nan, '-s', ...
    'Color', blue, 'MarkerFaceColor', blue, ...
    'LineWidth', 1.2, 'MarkerSize', 6);
axis(ax_legend, 'off');
lgd = legend(ax_legend, [h3070, h5050], ...
    {'R30:T70', 'R50:T50'}, ...
    'Location', 'northwest', 'Box', 'on');
title(lgd, 'Beamsplitter ratio');

%% Local functions

function outdata = load_outdata(data_root, n_iterations, ...
    bs_value, B, N, lambda, spectral_width, file_number)

    mat_file = fullfile( ...
        data_root, ...
        sprintf('iter%d', n_iterations), ...
        sprintf('BS%s', bs_value), ...
        sprintf('B%d', B), ...
        sprintf('N%d', N), ...
        sprintf('lambda%d', lambda), ...
        sprintf('width%d', spectral_width), ...
        file_number);

    if ~isfile(mat_file)
        warning('File not found: %s', mat_file);
        outdata = [];
        return;
    end

    loaded_data = load(mat_file);

    if isfield(loaded_data, 'outdata')
        outdata = loaded_data.outdata;
    else
        outdata = loaded_data;
    end
end

function results = make_results_table(x_values, loc_data, ...
    spec_data, x_name)

    results = table( ...
        x_values(:), ...
        loc_data(1,:).', ...
        loc_data(2,:).', ...
        spec_data(1,:).', ...
        spec_data(2,:).', ...
        'VariableNames', { ...
            x_name, ...
            'LocalizationPrecision_BS3070_nm', ...
            'LocalizationPrecision_BS5050_nm', ...
            'SpectralPrecisionGaussian_BS3070_nm', ...
            'SpectralPrecisionGaussian_BS5050_nm'});
end

function plot_pair(ax, x_values, y_values, orange, blue)
    hold(ax, 'on');
    plot(ax, x_values, y_values(1,:), '-o', ...
        'Color', orange, ...
        'MarkerFaceColor', orange, ...
        'LineWidth', 1.2, ...
        'MarkerSize', 6);
    plot(ax, x_values, y_values(2,:), '-s', ...
        'Color', blue, ...
        'MarkerFaceColor', blue, ...
        'LineWidth', 1.2, ...
        'MarkerSize', 6);
    box(ax, 'on');
    set(ax, 'FontSize', 16, 'LineWidth', 1);
end

function panel_label(ax, label_text)
    text(ax, -0.18, 1.04, label_text, ...
        'Units', 'normalized', ...
        'FontSize', 18, ...
        'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'bottom');
end
