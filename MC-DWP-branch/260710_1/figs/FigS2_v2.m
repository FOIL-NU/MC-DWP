% WZ 260522
% ref. 2023_Yeo_PhysicallyInformed\MC-DWP-main\
%   example.m, load_efficiency.m

clear; close all; clc
%% Nature-style default settings
visuScale = 2;
fontScale = 1.; 
xsize = 8.9;    % cm, Nature single column = 89 mm
ysize = 6;   % cm, choose based on your layout; max Nature height is 17 cm

setNatureStyle_v1(visuScale, fontScale);
fig = figureNatureStyle_v1(visuScale, xsize, ysize);

%% 
spectrometer.type = 'dwp';
spectrometer.wl_range = [450 850];
wl_range = spectrometer.wl_range;

% load dwp and ra_prism efficiency data
eff_data = readtable('eff_data.csv','PreserveVariableNames',true);          % WZ 260522 scattered data in Fig. S2

%% Fig. S2a
% load beamsplitter efficiency data
spectrometer.bs_split = '5050';
split = spectrometer.bs_split;

rawdata = readtable('bs_data.csv', 'PreserveVariableNames', true);
wl = rawdata{:, 'wavelength (nm)'};
relevant_wl = (wl>=wl_range(1)) & (wl<=wl_range(2));
p_transmit = rawdata{relevant_wl, strcat(split, ' p transmit')};
p_reflect = rawdata{relevant_wl, strcat(split, ' p reflect')};
s_transmit = rawdata{relevant_wl, strcat(split, ' s transmit')};
s_reflect = rawdata{relevant_wl, strcat(split, ' s reflect')};

bs_transmit = mean([p_transmit, s_transmit], 2)/100;
bs_reflect = mean([p_reflect, s_reflect], 2)/100;
r_vs_t_5050 = bs_transmit./bs_reflect; % WZ 260523 Fig. 1l

axisHandle(1) = subplot(2,2,1);     % WZ 260523 Fig. S2a
plot(wl_range(1):wl_range(2), bs_transmit, '--'); 
hold on; 
plot(wl_range(1):wl_range(2), bs_reflect, '--')
ylim([0 1])
scatter(eff_data{:, 'wavelength (nm)'}, eff_data{:, 'bs010_t'}, 30, [0.0660    0.4430    0.7450], 'filled')
scatter(eff_data{:, 'wavelength (nm)'}, eff_data{:, 'bs010_r'}, 30, [0.8660    0.3290         0], 'filled')
xlim([450 800]);
ylim([0 1])
xlabel('Wavelength (nm)')
ylabel('Efficiency')
% title('R50:T50 beamsplitter')

%% Fig. S2b
spectrometer.bs_split = '3070';
split = spectrometer.bs_split;

rawdata = readtable('bs_data.csv', 'PreserveVariableNames', true);
wl = rawdata{:, 'wavelength (nm)'};
relevant_wl = (wl>=wl_range(1)) & (wl<=wl_range(2));
p_transmit = rawdata{relevant_wl, strcat(split, ' p transmit')};
p_reflect = rawdata{relevant_wl, strcat(split, ' p reflect')};
s_transmit = rawdata{relevant_wl, strcat(split, ' s transmit')};
s_reflect = rawdata{relevant_wl, strcat(split, ' s reflect')};

bs_transmit = mean([p_transmit, s_transmit], 2)/100;
bs_reflect = mean([p_reflect, s_reflect], 2)/100;
r_vs_t_3070 = bs_transmit./bs_reflect; % WZ 260523 Fig. 1l

axisHandle(2) = subplot(2,2,2);     % WZ 260523 Fig. S2b 
plot(wl_range(1):wl_range(2), bs_transmit, '--'); 
hold on; 
plot(wl_range(1):wl_range(2), bs_reflect, '--')
ylim([0 1])
scatter(eff_data{:, 'wavelength (nm)'}, eff_data{:, 'bs049_t'}, 30, [0.0660    0.4430    0.7450], 'filled')
scatter(eff_data{:, 'wavelength (nm)'}, eff_data{:, 'bs049_r'}, 30, [0.8660    0.3290         0], 'filled')
xlim([450 800]);
ylim([0 1])
xlabel('Wavelength (nm)')
ylabel('Efficiency')
% title('R30:T70 beamsplitter')

%% Fig. S2c
% for right angle prism, take the mean of the efficiency values and assume it is constant.
rap_eff = mean(eff_data{:, 'ra_prism'});                                    % WZ 260522 Fig. S2c, scattered data

axisHandle(3) = subplot(2,2,3); 
scatter(eff_data{:, 'wavelength (nm)'}, eff_data{:, 'ra_prism'}, 30, [0.8660    0.3290         0], 'filled'); 
hold on
plot(wl_range(1):wl_range(2), rap_eff*ones(size(wl_range(1):wl_range(2))), 'color', [0.8660    0.3290         0], 'LineStyle', '--')
xlim([450 800])
ylim([0 1])
box on
xlabel('Wavelength (nm)')
ylabel('Efficiency')
% title('Right angle prism')

%% Fig. S2d 
% for dwp, smooth data with sgolay filter, then perform interpolation within
% the range. for values beyond 690nm, the last value is used to extrapolate.
dwp_eff = smoothdata(eff_data{:, 'dwp'},'sgolay');                          % WZ 260522 Fig. S2d, scattered data
dwp_eff = interp1(eff_data{:, 'wavelength (nm)'}, dwp_eff, ...
    wl_range(1):wl_range(2), 'pchip', dwp_eff(end));                            % WZ 260522 Fig. S2d, dash

axisHandle(4) = subplot(2,2,4); 
scatter(eff_data{:, 'wavelength (nm)'}, eff_data{:, 'dwp'}, 30, [0.0660    0.4430    0.7450], 'filled'); 
hold on
box on
xlim([450 800])
ylim([0 1])
plot(wl_range(1):wl_range(2), dwp_eff, 'color', [0.0660    0.4430    0.7450], 'LineStyle', '--')
xlabel('Wavelength (nm)')
ylabel('Efficiency')
% title('DWP')

%% Fig. 1l
visuScale = 2;
fontScale = 1.5; 
ysize = 6.22;
setNatureStyle_v1(visuScale, fontScale);
fig2 = figureNatureStyle_v1(visuScale, xsize, ysize);

semilogy(wl_range(1):wl_range(2), r_vs_t_3070, 'color', [0.8660    0.3290         0], 'LineStyle', '--', 'LineWidth', 3)
hold on
semilogy(wl_range(1):wl_range(2), r_vs_t_5050, 'color', [0.0660    0.4430    0.7450], 'LineWidth', 3)

ylim([0 4])
xlim([550 750])

xlabel('Wavelength (nm)')
ylabel({'First / zeroth order'; 'efficiency'})
set(gca, 'ytick', 1:4, 'yticklabel', 1:4)
legend('R30:T70', 'R50:T50', 'Location', 'Southwest')








