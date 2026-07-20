% WZ 260712 v1 
% S1. generate data 
% 
% ref. 2023_Yeo_PhysicallyInformed\MC-DWP-branch\Fig3be_S1_v1.m

clear; close all; clc % WZ 260522

%% sample script
%% output location, cG WZ 260710 

output_root = fullfile(projectRoot_v1(), 'results', 'MC-DWP-branch');

run_id = '260710_1';

assert(~isempty(run_id), ...
    'Cannot determine the run ID from the folder containing example.m.');

output_folder = fullfile(output_root, run_id, 'data');

fprintf('Run ID: %s\n', run_id);
fprintf('Output folder: %s\n', output_folder);

%% experimental parameters

% expNote. 10:10:80, (10:10:80)./2.355, 
for spectralSigma = (10:10:80)./2.355 % standard deviation = FWHM./2.355 
    n_iterations = 1000; 
    photons.N = 700;  % photon budget for both channels
    photons.B = 15;    % photons per pixel for both channels
    photons.B_equal = false;
    photons.mode = 'constant';

    % place varied parameters below...
    parameter_in1 = [680]; 

    %% default parameters
    % spectral characteristics
    spectral.type = 'gaussian'; % 'gaussian', or just the fluorophore name
    spectral.lambda = 670; % nm
    spectral.sigma  = spectralSigma;  % nm
    spectral.cov    = zeros(2);

    spectral.det_min = 450; % nm
    spectral.det_max = 850; % nm
    % camera characteristics

    camera.actualpxsize = 16000; % nm
    camera.readout_sigma = 2;
    camera.gain = 100;
    camera.adu = 14.3;
    % spectrometer characteristics

    spectrometer.type = 'dwp';

    spectrometer.bs_split = '5050';
    spectrometer.wl_range = [spectral.det_min,spectral.det_max];

    spectrometer.specdispersion = 5; %4.3; % nm/px

    spectrometer.ideal_params.eff0 = 0.265;
    spectrometer.ideal_params.eff1 = 0.550;
    % microscope characteristics

    microscope.NA = 1.49;
    microscope.magnification = 100;
    % simulation settings

    sim_settings.psf_size = [4,4];
    sim_settings.order0_fitmethod = 'average';
    sim_settings.order1_fitmethod = 'average';
    %% run simulation
    % prepare output parameters

    parameter_out = cell(1,length(parameter_in1));
    %% 
    % overwrite the relevant parameters in the loop

    for i1 = 1:length(parameter_in1)
        spectral.lambda = parameter_in1(i1);

        spectrometer.type = 'dwp';
        spectrometer.bs_split = '7030'; % expNote. '5050', '3070', '7030'

        outdata = ssmlm_sim(photons, sim_settings, ...
            spectrometer, spectral, camera, microscope, n_iterations, 8, ...
            output_folder);
        parameter_out{i1} = outdata;
    end

end


