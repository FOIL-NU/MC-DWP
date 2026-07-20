% WZ 260516 v1 
% ref. 2023_Yeo_PhysicallyInformed\MC-DWP-main\
%   example.m, ssmlm_sim.m 

clear; close all; clc 

%% Nature-style default settings
visuScale = 2;
fontScale = 1.2; 
xsize = 8.9;    % cm, Nature single column = 89 mm
ysize = 3.13;      % cm, choose based on the layout; max Nature height is 17 cm

setNatureStyle_v1(visuScale, fontScale);
fig = figureNatureStyle_v1(visuScale, xsize, ysize);

%% Fig. S1a 
wls = (400:900)*1e-3; % um 
pos = dwp_module(wls); % The unit of the input of the code is um. 

plot(wls*1e3, pos*1e3, 'color', [192, 0, 0]./255); 
xlabel('Wavelength (nm)'); ylabel('Deflection (mrad)')
xlim([400 900])
legend('Sellmeier', 'location', 'northwest')
legend('boxoff')








