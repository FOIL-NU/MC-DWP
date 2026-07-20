% cG WZ 260516 figure 

function fig = figureNatureStyle_v1(visuScale, xsize, ysize)
%CREATENATUREFIGURE Create a Nature-style figure with fixed physical size.
%
%   fig = figureNatureStyle_v1()
%   fig = figureNatureStyle_v1(visuScale)
%   fig = figureNatureStyle_v1(visuScale, width_cm, height_cm)
%
%   Default:
%       visuScale = 2
%       width_cm  = xsize*visuScale
%       height_cm = ysize*visuScale
%
%   Example:
%       fig = createNatureFigure(2, 8.9*2, 6.0*2);

    width_cm = xsize*visuScale;   % 8.9 cm is Nature single-column width.
    height_cm = ysize*visuScale;

    fig = figure('Units', 'centimeters', ...
        'Position', [2 2 width_cm height_cm], ...
        'PaperUnits', 'centimeters', ...
        'PaperPosition', [0 0 width_cm height_cm], ...
        'PaperSize', [width_cm height_cm], ...
        'Color', 'w');

end
