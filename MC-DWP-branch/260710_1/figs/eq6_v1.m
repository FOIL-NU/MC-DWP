function [spectral_precision, spectral_variance] = eq6_v1( ...
    N, b_bg, spectral_fwhm, sigma_y, a_y, a_lambda, b_ro, F_EM)
%EQ6_V1 Calculate spectral precision using Eq. (6) of Yeo et al.
%
%   spectral_precision = EQ6_V1(N, b_bg, spectral_fwhm, sigma_y, ...
%       a_y, a_lambda)
%   spectral_precision = EQ6_V1(..., b_ro, F_EM)
%   [spectral_precision, spectral_variance] = EQ6_V1(...)
%
%   Inputs
%   ------
%   N               Detected signal photons in the first-order spectral
%                   image.
%   b_bg            Mean detected background photons per pixel.
%   spectral_fwhm   Spectral full-width at half-maximum (nm).
%   sigma_y         Spatial standard deviation of the spectral image
%                   perpendicular to dispersion (same units as a_y).
%   a_y             Camera pixel size perpendicular to dispersion (same
%                   units as sigma_y).
%   a_lambda        Linear spectral dispersion (nm/pixel).
%   b_ro            Readout-noise standard deviation in photons. The
%                   default is 1.9 photons.
%   F_EM            EMCCD excess-noise correction factor. The default is
%                   sqrt(2), as specified in the paper.
%
%   Outputs
%   -------
%   spectral_precision
%                   Spectral standard deviation (nm).
%   spectral_variance
%                   Spectral variance from Eq. (6) (nm^2).
%
%   N and b_bg are photon counts after first-order optical losses. Apply
%   the selected beamsplitter and DWP efficiencies before calling this
%   function when starting from emitted photon counts.
%
%   Inputs may be scalars or arrays with compatible sizes. Equation (6)
%   assumes uniform dispersion, a Gaussian spectrum, and estimation by
%   the spectral-centroid method.
%
%   Reference: Yeo, Sun, and Zhang, J. Biomed. Opt. 29(S1), S11502,
%   Eq. (6).
%
%   This function is self-contained and does not depend on the current
%   folder or any machine-specific file path.
%
% Codex 260715 v1
%
% ------------ usage ------------ 
% spectral_peak = 680;
% NA = 1.49;
% psf_fwhm = 0.61 .* spectral_peak ./ NA;
% sigma_x = psf_fwhm ./ 2.355;
% sigma_y = sigma_x;
% N = 100:100:5000; 
% b_bg = 15;
% spectral_fwhm = 20*2.355; % fwhm = std * 2.355 
% a_y = 160; % nm 
% a_lambda = 5; % spectral dispersion, nm/px 
% b_ro = 1.9; 
% [spectral_precision, spectral_variance] = eq6_v1( ...
%     N, b_bg, spectral_fwhm, sigma_y, a_y, a_lambda, b_ro)
% figure; plot(N, spectral_precision)
% ylim([0 20])

narginchk(6, 8);

if nargin < 7 || isempty(b_ro)
    b_ro = 1.9;
end
if nargin < 8 || isempty(F_EM)
    F_EM = sqrt(2);
end

validateattributes(N, {'numeric'}, {'real', 'finite', 'positive'}, ...
    mfilename, 'N', 1);
validateattributes(b_bg, {'numeric'}, {'real', 'finite', 'nonnegative'}, ...
    mfilename, 'b_bg', 2);
validateattributes(spectral_fwhm, {'numeric'}, ...
    {'real', 'finite', 'positive'}, mfilename, 'spectral_fwhm', 3);
validateattributes(sigma_y, {'numeric'}, {'real', 'finite', 'positive'}, ...
    mfilename, 'sigma_y', 4);
validateattributes(a_y, {'numeric'}, {'real', 'finite', 'positive'}, ...
    mfilename, 'a_y', 5);
validateattributes(a_lambda, {'numeric'}, ...
    {'real', 'finite', 'positive'}, mfilename, 'a_lambda', 6);
validateattributes(b_ro, {'numeric'}, {'real', 'finite', 'nonnegative'}, ...
    mfilename, 'b_ro', 7);
validateattributes(F_EM, {'numeric'}, {'real', 'finite', 'positive'}, ...
    mfilename, 'F_EM', 8);

% Conversion factor from a Gaussian standard deviation to its FWHM.
c = 2 .* sqrt(2 .* log(2));

signal_term = spectral_fwhm.^2 ./ (c.^2 .* N);
background_term = 1024 .* b_bg .* spectral_fwhm.^3 .* sigma_y ./ ...
    (3 .* a_y .* a_lambda .* c.^3 .* N.^2);
readout_term = 1024 .* b_ro.^2 .* spectral_fwhm.^3 .* sigma_y ./ ...
    (3 .* a_y .* a_lambda .* c.^3 .* N.^2);
pixelation_term = a_lambda.^2 ./ 12;

spectral_variance = F_EM.^2 .* (signal_term + background_term) + ...
    readout_term + pixelation_term;
spectral_precision = sqrt(spectral_variance);

end
