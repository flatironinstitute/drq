% On-surface and off-surface timing figures for the article, in the layout
% of RRQ's timing figures: solid curves are the times of the local part for
% p=4,6,...,14 (off the surface including the closest points), dashed curves
% the mollified part at p=6 and p=8.  The data are written by
% examples/run.py stellarator and examples/run.py offsurf iltori.  Every
% figure of the paper is drawn at its printed size, 0.45 of the text width
% for one panel and 0.9 for two (2.31 and 4.61 in after exportgraphics crops
% the margins of the window), with 8 pt text and 7 pt legends.  The single
% and double layer panels share one legend below them.

clear;
close all;

script_dir = fileparts(mfilename('fullpath'));
root_dir = fileparts(fileparts(script_dir));
data_dir = fullfile(root_dir, 'examples', 'data');
figure_dir = fullfile(root_dir, 'docs', 'figures');
if ~isfolder(figure_dir)
    mkdir(figure_dir);
end

orders = [4, 6, 8, 10, 12, 14];
colors = [0.0000 0.4470 0.7410; ...
          0.8500 0.3250 0.0980; ...
          0.9290 0.6940 0.1250; ...
          0.4940 0.1840 0.5560; ...
          0.4660 0.6740 0.1880; ...
          0.3010 0.7450 0.9330];
markers = {'o','s','d','*','x','+'};

%% On-surface evaluation on the stellarator, scales n=1,...,5.
T = readtable(fullfile(data_dir, 'stellarator_stellarator.csv'), ...
    'VariableNamingRule', 'preserve');
meshes = 1:5;
npatch = grid_values(T, 'npatches', orders, meshes);
plot_rrq_pair(npatch, ...
    {grid_values(T, 'tS_local', orders, meshes), ...
     grid_values(T, 'tD_local', orders, meshes)}, ...
    {grid_values(T, 'tS_smooth', [6,8], meshes), ...
     grid_values(T, 'tD_smooth', [6,8], meshes)}, orders, colors, markers, ...
    'time (s)', fullfile(figure_dir, 'stellarator_timing.pdf'));
plot_stellarator_geometry(fullfile(figure_dir, 'stellarator_geometry.pdf'));

%% Off-surface evaluation on the interlocking tori, meshes n=1,...,4.
T = readtable(fullfile(data_dir, 'offsurf_iltori.csv'), ...
    'VariableNamingRule', 'preserve');
meshes = 1:4;
npatch = grid_values(T, 'npatches', orders, meshes);
plot_rrq_pair(npatch, ...
    {grid_values(T, 'toffS_local', orders, meshes) + ...
     grid_values(T, 'toffS_close', orders, meshes), ...
     grid_values(T, 'toffD_local', orders, meshes) + ...
     grid_values(T, 'toffD_close', orders, meshes)}, ...
    {grid_values(T, 'toffS_smooth', [6,8], meshes), ...
     grid_values(T, 'toffD_smooth', [6,8], meshes)}, orders, colors, markers, ...
    'time (s)', fullfile(figure_dir, 'iltori_timing.pdf'));
plot_iltori_geometry(fullfile(figure_dir, 'iltori_geometry.pdf'));


function values = grid_values(T, name, orders, meshes)
% values(i,j) is column name of the row with p = orders(i), n = meshes(j).
values = zeros(numel(orders), numel(meshes));
for i = 1:numel(orders)
    for j = 1:numel(meshes)
        row = T.p == orders(i) & T.n == meshes(j);
        if nnz(row) ~= 1 || ~isfinite(T.(name)(row)) || T.(name)(row) <= 0
            error('%s: no valid value for p=%d, n=%d.', name, orders(i), ...
                meshes(j));
        end
        values(i,j) = T.(name)(row);
    end
end
end


function plot_rrq_pair(npatch, correction, smooth, orders, colors, markers, ...
    y_label, output_file)
% the single layer (left) and double layer (right) panels, with one legend
% below both
fig = figure('Color','w','Units','inches','Position',[1,1,4.89,2.6]);
t = tiledlayout(fig, 1, 2, 'TileSpacing','compact', 'Padding','compact');
for k = 1:2
    ax = nexttile(t);
    [curves, refs] = plot_rrq_times(ax, npatch, correction{k}, smooth{k}, ...
        orders, colors, markers, y_label);
end
labels = [arrayfun(@(p) sprintf('$p=%d$',p), orders, 'UniformOutput',false), ...
          {'mollified part $(\varepsilon=10^{-6})\quad$','mollified part $(\varepsilon=10^{-8})\quad$'}];
lgd = legend(nexttile(t, 1), [curves, refs], labels, 'Interpreter','latex', ...
    'FontSize',7,'NumColumns',4,'Box','on', ...
    'Color','white','TextColor','black','EdgeColor',[0.25 0.25 0.25]);
lgd.Layout.Tile = 'south';
exportgraphics(fig, output_file, 'ContentType','vector', ...
    'BackgroundColor','white');
close(fig);
end


function [curves, refs] = plot_rrq_times(ax, npatch, correction, smooth, ...
    orders, colors, markers, y_label)
disableDefaultInteractivity(ax);
ax.Toolbar.Visible = 'off';
hold(ax, 'on');
curves = gobjects(1, numel(orders));
for ip = 1:numel(orders)
    curves(ip) = loglog(ax, npatch(ip,:), correction(ip,:), '-', ...
        'Color', colors(ip,:), 'LineWidth', 1.0, 'Marker', markers{ip}, ...
        'MarkerSize', 4.5, 'MarkerFaceColor', 'none');
end
refs = gobjects(1,2);
refs(1) = loglog(ax, npatch(2,:), smooth(1,:), '--', ...
    'Color', colors(2,:), 'LineWidth', 1.0, 'Marker', markers{2}, ...
    'MarkerSize', 4.5, 'MarkerFaceColor', 'none');
refs(2) = loglog(ax, npatch(3,:), smooth(2,:), '--', ...
    'Color', colors(3,:), 'LineWidth', 1.0, 'Marker', markers{3}, ...
    'MarkerSize', 4.5, 'MarkerFaceColor', 'none');
grid(ax, 'on');
box(ax, 'on');
ax.XMinorGrid = 'on';
ax.YMinorGrid = 'on';
ax.GridAlpha = 0.32;
ax.MinorGridAlpha = 0.24;
ax.FontName = 'Times New Roman';
ax.FontSize = 8;
ax.LineWidth = 0.5;
ax.TickDir = 'out';
% Force a white background with light-gray grid, matching the convergence
% panels and the accepted RRQ figures.  Newer MATLAB builds default to a
% dark axes theme in headless mode, so these are set explicitly.
ax.Color = 'white';
ax.XColor = 'black';
ax.YColor = 'black';
ax.GridColor = [0.72 0.72 0.72];
ax.MinorGridColor = [0.86 0.86 0.86];
% Match the accepted RRQ timing panels: use the p=8 patch sequence as the
% common abscissa labels.  Three labels remain distinct at the printed
% panel width; all mesh sizes retain their plotted markers.
if size(npatch,2) == 5
    ax.XTick = unique(npatch(3,[1,2,4]));
else
    ax.XTick = unique(npatch(3,[1,2,end]));
end
xlabel(ax, '$N_{\mathrm{patches}}$', 'Interpreter','latex','FontSize',8);
ylabel(ax, y_label, 'Interpreter','latex','FontSize',8);
axis(ax, 'tight');
pbaspect(ax, [5,4,1]);
% Re-assert logarithmic axes: on this MATLAB build ``axis tight`` reverts a
% loglog plot to linear scaling.  The accepted RRQ timing panels are log-log
% (see stellarator_timing.m), so both scales are restored before export.
set(ax, 'XScale', 'log', 'YScale', 'log');
% Keep the endpoint markers inside the axes.  The integration orders change
% their relative positions.
all_times = [correction(:); smooth(:)];
xlim(ax, [min(npatch(:))/1.2, max(npatch(:))*1.2]);
ylim(ax, [min(all_times)/1.4, max(all_times)*1.4]);
% Label every decade; the default labels every second one, which can leave
% a single label on the axis.
ax.YTick = 10.^(ceil(log10(min(all_times)/1.4)):floor(log10(max(all_times)*1.4)));
end


function [vertices, faces] = periodic_tri_mesh(x, y, z)
[nu,nv] = size(x);
vertices = [x(:), y(:), z(:)];
faces = zeros(2*nu*nv,3);
k = 0;
for iu = 1:nu
    iu1 = mod(iu,nu)+1;
    for iv = 1:nv
        iv1 = mod(iv,nv)+1;
        q00 = sub2ind([nu,nv],iu,iv);
        q10 = sub2ind([nu,nv],iu1,iv);
        q01 = sub2ind([nu,nv],iu,iv1);
        q11 = sub2ind([nu,nv],iu1,iv1);
        k = k+1; faces(k,:) = [q00,q10,q11];
        k = k+1; faces(k,:) = [q00,q11,q01];
    end
end
end


function finish_geometry(fig, ax, output_file, view_angles)
axis(ax, 'equal');
axis(ax, 'off');
view(ax, view_angles(1), view_angles(2));
ax.Projection = 'perspective';
camlight(ax, 'headlight');
lighting(ax, 'gouraud');
material(ax, 'dull');
% Dense triangulated meshes are rasterized at 600 dpi, as in the sphere,
% torus, and cushion geometry panels; a vector export of thousands of
% patches would bloat the PDF to tens of MB with no visible benefit.
exportgraphics(fig, output_file, 'ContentType','image', ...
    'Resolution', 600, 'BackgroundColor','white');
close(fig);
end


function plot_stellarator_geometry(output_file)
nu = 44; nv = 132;
[u,v] = ndgrid((0:nu-1)*(2*pi/nu), (0:nv-1)*(2*pi/nv));
x = zeros(size(u)); y = x; z = x;
coeff = [-1,-1, 0.17; -1,0, 0.11; 0,0,1.0; 1,0,4.5; ...
          2,0,-0.25; 0,1,0.07; 2,1,-0.45];
for k = 1:size(coeff,1)
    i = coeff(k,1); j = coeff(k,2); d = coeff(k,3);
    phase = (1-i)*u + j*v;
    x = x + d*cos(v).*cos(phase);
    y = y + d*sin(v).*cos(phase);
    z = z + d*sin(phase);
end
[vertices,faces] = periodic_tri_mesh(x,y,z);
fig = figure('Color','w','Units','inches','Position',[1,1,4.4,3.5]);
ax = axes(fig);
patch(ax, 'Vertices',vertices,'Faces',faces,'FaceColor',[0.78,0.80,0.83], ...
    'EdgeColor',[0.28,0.30,0.33],'LineWidth',0.13,'FaceLighting','gouraud');
finish_geometry(fig, ax, output_file, [-35,24]);
end


function plot_iltori_geometry(output_file)
nu = 32; nv = 96;
[theta,phi] = ndgrid((0:nu-1)*(2*pi/nu), (0:nv-1)*(2*pi/nv));
x0 = (3+0.5*cos(theta)).*cos(phi);
y0 = (3+0.5*cos(theta)).*sin(phi);
z0 = 0.5*sin(theta);
fig = figure('Color','w','Units','inches','Position',[1,1,6.0,3.2]);
ax = axes(fig);
hold(ax,'on');
for component = 1:4
    x = x0; y = y0; z = z0;
    if component == 3
        x = x + 2*4.95;
    elseif component == 2 || component == 4
        x = x + (component-1)*4.95;
        y_old = y;
        y = z;
        z = -y_old;
    end
    [vertices,faces] = periodic_tri_mesh(x,y,z);
    patch(ax, 'Vertices',vertices,'Faces',faces, ...
        'FaceColor',[0.80,0.81,0.83],'EdgeColor',[0.31,0.32,0.34], ...
        'LineWidth',0.11,'FaceLighting','gouraud');
end
finish_geometry(fig, ax, output_file, [-29,23]);
end
