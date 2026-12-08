function plot_accuracy()
%PLOT_ACCURACY Figures of the accuracy study.
%
% Reads examples/data/{green_sphere,adaptive_conv_torus}.csv, written by
% examples/run.py, and writes
%   docs/figures/sphere_convergence.pdf
%   docs/figures/adaptive_convergence.pdf
% The panels plot the relative l-inf error E_inf against the number of
% patches.  Every figure of the paper is drawn at its printed size, 0.45 of
% the text width for one panel and 0.9 for two (2.31 and 4.61 in after
% exportgraphics crops the margins of the window), with 8 pt text and 7 pt
% legends and annotations, and is included at that width.  The legend lies
% below the panels, and two panels with the same curves share one legend.

script_dir = fileparts(mfilename('fullpath'));
root_dir = fileparts(fileparts(script_dir));
data_dir = fullfile(root_dir, 'examples', 'data');
figure_dir = fullfile(root_dir, 'docs', 'figures');
if ~isfolder(figure_dir)
    mkdir(figure_dir);
end
opts = {'VariableNamingRule', 'preserve'};
orders = 4:2:14;

sphere = readtable(fullfile(data_dir, 'green_sphere.csv'), opts{:});
% on the sphere S[u] = u/17 and D[u] = -u/34 at the surface; the program's
% errors are relative to these potentials, the plotted ones to max|u|
sphere.ES = sphere.errS / 17;
sphere.ED = sphere.errD / 34;
[fig, t] = new_figure([4.89 2.07], 2);
curves = plot_convergence(nexttile(t), sphere, 'ES', orders, [30 3000], ...
  12 .* [2 4 8 14].^2, 1e-14);
plot_convergence(nexttile(t), sphere, 'ED', orders, [30 3000], ...
  12 .* [2 4 8 14].^2, 1e-14);
save_figure(fig, t, curves, orders, 3, ...
  fullfile(figure_dir, 'sphere_convergence.pdf'));

adaptive = readtable(fullfile(data_dir, 'adaptive_conv_torus.csv'), opts{:});
% p = 12 and 14 are left out: the regularization error dominates for
% p >= 10, and their errors nearly coincide with those of p = 10.
% dashed: the orders p-1 for p <= 8 in h, with h^2 ~ 1/N_patches, through
% the curve of p from base mesh n1 to n2, shifted by the factor (columns:
% order, p, n1, n2, factor)
[fig, t] = new_figure([2.37 2.25], 1);
curves = plot_convergence(nexttile(t), adaptive, 'err', 4:2:10, ...
  [450 4.6e4], [567 6933 40782], 1e-12, ...
  [3 4 5 10 4; 5 6 5 10 4; 7 8 5 10 6]);
save_figure(fig, t, curves, 4:2:10, 2, ...
  fullfile(figure_dir, 'adaptive_convergence.pdf'));
end

function [fig, t] = new_figure(size_in, npanels)
fig = figure('Color', 'w', 'Units', 'inches', ...
  'Position', [1 1 size_in], 'Visible', 'off');
t = tiledlayout(fig, 1, npanels, 'TileSpacing', 'compact', ...
  'Padding', 'compact');
end

function save_figure(fig, t, curves, orders, ncolumns, output_file)
% one legend below all panels
lgd = legend(nexttile(t, 1), curves, compose('$p=%d$', orders), ...
  'NumColumns', ncolumns, 'Interpreter', 'latex', ...
  'FontSize', 7, 'Box', 'on', 'Color', 'white', ...
  'TextColor', 'black', 'EdgeColor', [0.25 0.25 0.25]);
lgd.Layout.Tile = 'south';
exportgraphics(fig, output_file, 'ContentType', 'vector');
close(fig);
end

function [colors, markers] = order_style()
colors = [0.0000 0.4470 0.7410; ...
          0.8500 0.3250 0.0980; ...
          0.9290 0.6940 0.1250; ...
          0.4940 0.1840 0.5560; ...
          0.4660 0.6740 0.1880; ...
          0.3010 0.7450 0.9330];
markers = {'o', 's', 'd', '*', 'x', '+'};
end

function style_axes(ax)
set(ax, 'XMinorTick', 'on', 'YMinorTick', 'on', ...
  'XMinorGrid', 'on', 'YMinorGrid', 'on', ...
  'TickLabelInterpreter', 'latex', ...
  'FontName', 'Times New Roman', 'FontSize', 8, ...
  'Color', 'white', 'XColor', 'black', 'YColor', 'black', ...
  'GridColor', [0.72 0.72 0.72], 'MinorGridColor', [0.86 0.86 0.86], ...
  'GridAlpha', 0.45, 'MinorGridAlpha', 0.30, ...
  'LineWidth', 0.5, 'Box', 'on');
grid(ax, 'on');
end

function curves = plot_convergence(ax, data, column, orders, xlimits, ...
  xticks, ymin, refs)
if nargin < 8, refs = zeros(0, 5); end
hold(ax, 'on');
[colors, markers] = order_style();
curves = gobjects(numel(orders), 1);
for k = 1:numel(orders)
  c = orders(k)/2 - 1;            % p = 4,...,14 have the same style everywhere
  rows = sortrows(data(data.p == orders(k), :), 'n');
  curves(k) = loglog(ax, rows.npatches, rows.(column), '-', ...
    'Color', colors(c, :), 'LineWidth', 1.0, ...
    'Marker', markers{c}, 'MarkerSize', 4.5, ...
    'MarkerFaceColor', 'none');
end
for k = 1:size(refs, 1)
  rows = sortrows(data(data.p == refs(k, 2), :), 'n');
  i1 = find(rows.n == refs(k, 3));
  i2 = find(rows.n == refs(k, 4));
  x = [rows.npatches(i1) rows.npatches(i2)];
  y = refs(k, 5)*rows.(column)(i1)*(x/x(1)).^(-refs(k, 1)/2);
  loglog(ax, x, y, '--', 'Color', 'black', 'LineWidth', 0.6, ...
    'HandleVisibility', 'off');
  % label at the middle of the line, on the side away from the curve
  if refs(k, 5) > 1
    side = {'left', 'bottom'};
  else
    side = {'right', 'top'};
  end
  text(ax, sqrt(prod(x)), sqrt(prod(y)), sprintf('$h^{%d}$', refs(k, 1)), ...
    'Interpreter', 'latex', 'FontSize', 7, 'Color', 'black', ...
    'HorizontalAlignment', side{1}, 'VerticalAlignment', side{2});
end
set(ax, 'XScale', 'log', 'YScale', 'log', 'XTick', xticks, ...
  'YTick', 10.^(round(log10(ymin)):2:0));
style_axes(ax);
xlim(ax, xlimits);
ylim(ax, [ymin 1]);
xlabel(ax, '$N_{\mathrm{patches}}$', 'Interpreter', 'latex', 'FontSize', 8);
ylabel(ax, '$E_\infty$', 'Interpreter', 'latex', 'FontSize', 8);
end
