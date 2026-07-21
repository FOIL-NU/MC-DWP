% WZ 260715 v1
% Overlay the Fig. 3a and Fig. 3d Monte Carlo results with the theoretical
% predictions from Eqs. (5) and (6) of Yeo et al.

%% Load the simulation analysis when needed
% The intended sequence is Fig3ad_S1_v1, Fig3ad_S2_v2, then this script.
% Reuse the open S2 figures when available. In a fresh MATLAB session,
% locate the repository automatically and run the S2 analysis first.
analysis_ready = exist('fig3a', 'var') && isgraphics(fig3a) && ...
    exist('fig3d', 'var') && isgraphics(fig3d) && ...
    exist('N_values', 'var') && exist('background_photons', 'var') && ...
    exist('lambda', 'var');

if ~analysis_ready
    script_file = mfilename('fullpath');
    figs_folder = fileparts(script_file);
    trial_folder = fileparts(figs_folder);
    branch_folder = fileparts(trial_folder);
    run(fullfile(branch_folder, 'setup.m'));
    Fig3ad_S2_v2
end

clear analysis_ready

% overlay with localization precision, eq. 5
loc_prec_eq = eq5_v1(N_values(1):N_values(end), background_photons/2, lambda);
figure(fig3a); 
hold on
plot(N_values(1):N_values(end), loc_prec_eq, 'k--')
set(gca, 'fontsize', 16)

% overlay with spectral precision, eq. 6
NA = 1.49;
psf_fwhm = 0.61 .* lambda ./ NA;
sigma_x = psf_fwhm ./ 2.355;
sigma_y = sigma_x;
spectral_fwhm = 20*2.355; % fwhm = std * 2.355 
a_y = 160; % nm 
a_lambda = 5; % spectral dispersion, nm/px 
b_ro = 1.9; 
[spectral_precision, spectral_variance] = eq6_v1( ...
    N_values(1):N_values(end), background_photons/2, spectral_fwhm, sigma_y, a_y, a_lambda, b_ro); 

figure(fig3d);
hold on
plot(N_values(1):N_values(end), spectral_precision, 'k--')
ylim([0 20])
legend( ...
    {'fitted Gaussians', ...
    'spectral centroids'}, ...
    'Location', 'northeast');
legend('boxoff')
set(gca, 'fontsize', 16)


