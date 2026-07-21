% WZ 260715 v1
% Overlay the Fig. 3b and Fig. 3e Monte Carlo results with the theoretical
% predictions from Eqs. (5) and (6) of Yeo et al.

%% Load the simulation analysis when needed
% The intended sequence is Fig3be_S1_v1, Fig3be_S2_v2, then this script.
% Reuse the open S2 figures when available. In a fresh MATLAB session,
% locate the repository automatically and run the S2 analysis first.
analysis_ready = exist('fig3b', 'var') && isgraphics(fig3b) && ...
    exist('fig3e', 'var') && isgraphics(fig3e) && ...
    exist('B_values', 'var') && exist('N', 'var') && ...
    exist('lambda', 'var');

if ~analysis_ready
    script_file = mfilename('fullpath');
    figs_folder = fileparts(script_file);
    trial_folder = fileparts(figs_folder);
    branch_folder = fileparts(trial_folder);
    run(fullfile(branch_folder, 'setup.m'));
    Fig3be_S2_v2
end

clear analysis_ready

% overlay with localization precision, eq. 5
loc_prec_eq = eq5_v1(N, B_values(1):B_values(end), lambda);
figure(fig3b); 
hold on
plot(B_values(1):B_values(end), loc_prec_eq, 'k--')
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
    N, B_values(1):B_values(end), spectral_fwhm, sigma_y, a_y, a_lambda, b_ro); 

figure(fig3e);
hold on
plot(B_values(1):B_values(end), spectral_precision, 'k--')
ylim([0 20])
legend( ...
    {'fitted Gaussians', ...
    'spectral centroids'}, ...
    'Location', 'northeast');
legend('boxoff')
set(gca, 'fontsize', 16)


