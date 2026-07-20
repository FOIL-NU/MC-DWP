% Yeo, W.-H., Sun, C. & Zhang, H. F. Physically informed Monte Carlo simulation of dual-wedge prism-based spectroscopic single-molecule localization microscopy. JBO 29, S11502 (2023).
% WZ 260502 v1 
% WZ 260516 v2 applied the simplified figure settings, setNatureStyle_v1.m, figureNatureStyle_v1.m 

clear; close all; clc

%% Nature-style default settings
visuScale = 2;
fontScale = 1.5; 
xsize = 8.9;    % cm, Nature single column = 89 mm
ysize = 6.22;   % cm, choose based on your layout; max Nature height is 17 cm

setNatureStyle_v1(visuScale, fontScale);
fig = figureNatureStyle_v1(visuScale, xsize, ysize);

%% equation (1)
lambda = 400:700; % nm 

xi = @(lambda) (lambda - 650)/144.342; 
f_lambda = @(xi) (8495*xi + 6132)./(xi.^2 + 29.82*xi + 74.03); % nm 
x_disp_nm = f_lambda(xi(lambda)); 

plot(lambda, x_disp_nm)
% axis equal
xlim([min(lambda), max(lambda)])
ylim([min(x_disp_nm), max(x_disp_nm)])
xlabel('Wavelength \lambda (nm)');
ylabel('Deflection x_{disp} (nm)')

%% to match what is shown in Fig.1k 

x_disp_percentage = (f_lambda( xi( lambda(lambda>=450)) ) - f_lambda( xi(450) ))./ ...
    ( f_lambda(xi(700)) - f_lambda(xi(450)) ) * 100; % *100 to convert to percentage 

ysize = 6.22; 
fig2 = figureNatureStyle_v1(visuScale, xsize, ysize);
plot(lambda(lambda>=450), x_disp_percentage)%, 'color', [192/255 0 0])
xlim([min(lambda), max(lambda)])
ylim([min(x_disp_percentage), max(x_disp_percentage)])

xlabel('Wavelength \lambda (nm)')%, 'color', [192/255 0 0]);
ylabel('Deflection x_{disp} (%)')%, 'color', [192/255 0 0])

%% WZ 260503 physical meaning of the equation (1)
figure(fig);        % set fig as current figure
hold on
yline(0, '--', 'No bias', 'LineWidth', 1.0*visuScale, 'FontSize', 7*visuScale*fontScale, 'color', 'k')

fig3 = figureNatureStyle_v1(visuScale, xsize, ysize);

lambda_noiseless_meas = lambda + x_disp_nm; % ideal noiseless measurement considering the deflection of DWP 
plot(lambda, lambda_noiseless_meas)
axis equal
xlim([min(lambda), max(lambda)])
ylim([min(lambda_noiseless_meas) max(lambda_noiseless_meas)])
xlabel('Wavelength \lambda (nm)');
ylabel('Deflected wavelength (nm)')

hold on
plot(lambda, lambda, '--', 'LineWidth', 1.0*visuScale, 'color', 'k')
set(gca, 'XTick', 400:100:700, ...
    'XTickLabel', {'400', '', '', '700'}, 'XTickLabelRotation', 0);

 
























