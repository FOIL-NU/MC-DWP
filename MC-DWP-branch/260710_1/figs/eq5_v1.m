function localization_precision = eq5_v1(N_emitted, b_bg_per_pixel, spectral_peak)
%EQ5_V1 Calculate localization precision using Eq. (5) of Yeo et al.
%
%   localization_precision = EQ5_V1(N_emitted, b_bg_per_pixel, ...
%       spectral_peak)
%
%   Inputs
%   ------
%   N_emitted        Number of photons emitted by the fluorophore.
%   b_bg_per_pixel   Background photons per pixel in the zeroth-order
%                    localization image (after optical losses).
%   spectral_peak    Emission spectral peak in nm.
%
%   Output
%   ------
%   localization_precision
%                    Localization standard deviation in nm.
%
%   Inputs may be scalars or arrays with compatible sizes. For example,
%   EQ5_V1(100:100:5000, 15, 680) returns precision versus photon count.
%
%   The fixed system parameters match the Fig. 3 overlay scripts:
%   NA = 1.49, effective pixel size = 160 nm, readout-noise standard
%   deviation = 1.9 photons, and the Fig. S2 zeroth-order efficiency.
%
%   This function is self-contained and does not depend on the current
%   folder or any machine-specific file path.
% 
% Codex 260715 v1 

narginchk(3, 3);
validateattributes(N_emitted, {'numeric'}, ...
    {'real', 'finite', 'positive'}, mfilename, 'N_emitted', 1);
validateattributes(b_bg_per_pixel, {'numeric'}, ...
    {'real', 'finite', 'nonnegative'}, mfilename, 'b_bg_per_pixel', 2);
validateattributes(spectral_peak, {'numeric'}, ...
    {'real', 'finite', 'positive'}, mfilename, 'spectral_peak', 3);

% Fixed imaging-system parameters.
NA = 1.49;
a_x = 160;                 % effective camera pixel size (nm)
b_ro = 1.9;                % readout-noise standard deviation (photons)
order0_efficiency = ((0.4707 + 0.484) / 2) * 0.9745;

% Emitted signal photons are reduced by the zeroth-order optical
% throughput. The background input is already specified at the camera.
N_localization = order0_efficiency .* N_emitted;

% Diffraction-limited spatial PSF width.
psf_fwhm = 0.61 .* spectral_peak ./ NA;
sigma_x = psf_fwhm ./ 2.355;
s2 = sigma_x.^2 + a_x.^2 ./ 12;

% Equation (5) gives the variance; return its square root (precision).
tau = 2 .* pi .* (b_bg_per_pixel + b_ro.^2) .* s2 ...
    ./ (N_localization .* a_x.^2);
delta_x_squared = s2 ./ N_localization .* ...
    (1 + 4 .* tau + sqrt(2 .* tau ./ (1 + 4 .* tau)));
localization_precision = sqrt(delta_x_squared);

end
