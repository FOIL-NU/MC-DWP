% cG WZ 260710 v1
% S2. quantify the precision and bias results from Fig3be_S1_v1.m
% ref. Fig3ad_S2_v2.m
% 
% WZ 260710 v2 changed the definition of Background photons, 
% plot along the bkg from two channels to match the Fig. 3b and 3e in the paper  

clear;
close all;
clc;

%% Data location
%
% !!! Check that these parameters match Fig3be_S1_v1.m.
%

run_id = '260710_1';
data_root = fullfile(projectRoot_v1(), 'results', ...
    'MC-DWP-branch', run_id, 'data');

n_iterations = 1000;
N = 700;                       % photons.N
lambda = 680;                  % spectral.lambda used in S1
spectral_width = 20;           % spectral.sigma
file_number = '001.mat';

% Background photons per pixel used in Fig3be_S1_v1.m
B_values = (0:5:50);      % (0:5:50); [1 5:5:50]

% Effective camera pixel size in the sample plane
camera_pxsize = 160;           % nm

%% Preallocate results

n_points = numel(B_values);

localization_precision = nan(1, n_points);
spectral_precision_gaussian = nan(1, n_points);
spectral_precision_centroid = nan(1, n_points);

% Signed localization biases along x and y. The bias magnitude is the
% Euclidean magnitude of the two-dimensional mean-error vector.
localization_bias_x = nan(1, n_points);
localization_bias_y = nan(1, n_points);
localization_bias_magnitude = nan(1, n_points);

% Signed spectral biases for the two wavelength estimators.
spectral_bias_gaussian = nan(1, n_points);
spectral_bias_centroid = nan(1, n_points);

outdata_all = cell(1, n_points);

%% Load and quantify results

for i = 1:n_points

    B = B_values(i);

    mat_file = fullfile( ...
        data_root, ...
        sprintf('iter%d', n_iterations), ...
        'BS5050', ...
        sprintf('B%d', B), ...
        sprintf('N%d', N), ...
        sprintf('lambda%d', lambda), ...
        sprintf('width%d', spectral_width), ...
        file_number);

    if ~isfile(mat_file)
        warning('File not found: %s', mat_file);
        continue;
    end

    loaded_data = load(mat_file);

    % Retrieve outdata from the MAT file.
    if isfield(loaded_data, 'outdata')
        outdata = loaded_data.outdata;
    else
        % Use this when the fields of outdata were saved directly.
        outdata = loaded_data;
    end

    outdata_all{i} = outdata;

    % Fig. 3(b): localization precision
    localization_precision(i) = outdata.order0_loc_prec;

    % Localization bias. order0_peak_estd is in camera pixels, whereas
    % order0_peak_true is in nm.
    localization_error = ...
        outdata.order0_peak_estd .* camera_pxsize ...
        - outdata.order0_peak_true;

    localization_bias_x(i) = ...
        mean(localization_error(:,1), 'omitnan');
    localization_bias_y(i) = ...
        mean(localization_error(:,2), 'omitnan');
    localization_bias_magnitude(i) = hypot( ...
        localization_bias_x(i), localization_bias_y(i));

    % Fig. 3(e): spectral precision from fitted Gaussian
    spectral_precision_gaussian(i) = ...
        std(outdata.order1_peak_estd(:,1), 0, 'omitnan');

    % Fig. 3(e): spectral precision from spectral centroid
    spectral_precision_centroid(i) = ...
        std(outdata.order1_centroid_estd, 0, 'omitnan');

    % Spectral bias relative to the ground-truth wavelength.
    spectral_error_gaussian = ...
        outdata.order1_peak_estd(:,1) - outdata.order1_peak_true(:);
    spectral_error_centroid = ...
        outdata.order1_centroid_estd(:) - outdata.order1_peak_true(:);

    spectral_bias_gaussian(i) = ...
        mean(spectral_error_gaussian, 'omitnan');
    spectral_bias_centroid(i) = ...
        mean(spectral_error_centroid, 'omitnan');

end

%% Display extracted results

results = table( ...
    B_values(:), ...
    localization_precision(:), ...
    spectral_precision_gaussian(:), ...
    spectral_precision_centroid(:), ...
    localization_bias_x(:), ...
    localization_bias_y(:), ...
    localization_bias_magnitude(:), ...
    spectral_bias_gaussian(:), ...
    spectral_bias_centroid(:), ...
    'VariableNames', { ...
        'BackgroundPhotonsPerPixel', ...
        'LocalizationPrecision_nm', ...
        'SpectralPrecisionGaussian_nm', ...
        'SpectralPrecisionCentroid_nm', ...
        'LocalizationBiasX_nm', ...
        'LocalizationBiasY_nm', ...
        'LocalizationBiasMagnitude_nm', ...
        'SpectralBiasGaussian_nm', ...
        'SpectralBiasCentroid_nm'});

disp(results);

%% Fig. 3(b): localization precision

fig3b = figure('Color', 'white');

plot(B_values, localization_precision, ...
    'ko', ...
    'LineWidth', 1.2, ...
    'MarkerSize', 6, ...
    'MarkerFaceColor', 'k');

xlabel('Background photons per pixel (B)');
ylabel('Localization precision (nm)');

xlim([0 max(B_values)]) 
ylim([0 20])
box on;
set(gca, 'FontSize', 12, 'LineWidth', 1);

%% Fig. 3(e): spectral precision

fig3e = figure('Color', 'white');

plot(B_values, spectral_precision_gaussian, ...
    'ko', ...
    'LineWidth', 1.2, ...
    'MarkerSize', 6, ...
    'MarkerFaceColor', 'k');
hold on;
plot(B_values, spectral_precision_centroid, ...
    'kx', ...
    'LineWidth', 1.2, ...
    'MarkerSize', 7);

xlabel('Background photons per pixel (B)');
ylabel('Spectral precision (nm)');
legend( ...
    {'Simulation with fitted Gaussians', ...
     'Simulation with spectral centroids'}, ...
    'Location', 'northwest');

xlim([0 max(B_values)]) 
ylim([0 20])
box on;
set(gca, 'FontSize', 12, 'LineWidth', 1);

%% Localization bias

figure('Color', 'white');

plot(B_values, localization_bias_x, ...
    'ko-', 'LineWidth', 1.2, 'MarkerSize', 6, ...
    'MarkerFaceColor', 'k');
hold on;
plot(B_values, localization_bias_y, ...
    'ks-', 'LineWidth', 1.2, 'MarkerSize', 6);
plot(B_values, localization_bias_magnitude, ...
    'g^-', 'LineWidth', 1.2, 'MarkerSize', 6);
yline(0, 'k--', 'LineWidth', 1);

xlabel('Background photons per pixel (B)');
ylabel('Localization bias (nm)');
legend({'x bias', 'y bias', 'Bias magnitude'}, ...
    'Location', 'best');
legend('boxoff')

xlim([0 max(B_values)]) 
ylim([-10 10])
box on;
set(gca, 'FontSize', 12, 'LineWidth', 1);

%% Spectral bias

figure('Color', 'white');

plot(B_values, spectral_bias_gaussian, ...
    'ro-', 'LineWidth', 1.2, 'MarkerSize', 6, ...
    'MarkerFaceColor', 'k');
hold on;
plot(B_values, spectral_bias_centroid, ...
    'rx-', 'LineWidth', 1.2, 'MarkerSize', 7);
yline(0, 'k--', 'LineWidth', 1);

xlabel('Background photons per pixel (B)');
ylabel('Spectral bias (nm)');
legend({'Simulation with fitted Gaussians', ...
        'Simulation with spectral centroids'}, ...
    'Location', 'best');
legend('boxoff')

xlim([0 max(B_values)]) 
ylim([-10 10])
box on;
set(gca, 'FontSize', 12, 'LineWidth', 1);
