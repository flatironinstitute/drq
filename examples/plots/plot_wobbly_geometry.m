% The adaptive mesh of the wobbly torus with pins, colored by patch level:
% the whole surface and a close-up of one pin with the patch edges, whose
% region is marked on the whole surface by a box with an arrow to the
% close-up.  The data are written by
%   bin/lap_green wobbly 7 0 file=examples/data/wobbly.go3 mesh=examples/data/wobbly_mesh.dat
% (the corners and the level of every patch of the balanced mesh).  As
% every figure of the paper, it is drawn at its printed size (two panels,
% 0.9 of the text width, 4.61 in) with 8 pt text.

clear;
close all;

script_dir = fileparts(mfilename('fullpath'));
root_dir = fileparts(fileparts(script_dir));
data_dir = fullfile(root_dir, 'examples', 'data');
figure_dir = fullfile(root_dir, 'docs', 'figures');
if ~isfolder(figure_dir)
    mkdir(figure_dir);
end

M = readmatrix(fullfile(data_dir, 'wobbly_mesh.dat'), 'FileType', 'text');
np = size(M, 1);
vertices = reshape(M(:, 1:9)', 3, 3*np)';
faces = reshape(1:3*np, 3, np)';
lev = M(:, 10);
nlev = max(lev) + 1;
cmap = parula(nlev);

fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 4.61 1.77]);
theme(fig, 'light');
t = tiledlayout(fig, 1, 7, 'TileSpacing', 'compact', 'Padding', 'tight');

ax1 = nexttile(t, [1 4]);
patch(ax1, 'Vertices', vertices, 'Faces', faces, 'FaceVertexCData', lev, ...
  'FaceColor', 'flat', 'EdgeColor', 'none', 'CDataMapping', 'direct');
shade(ax1, cmap, [-20 38]);
axis(ax1, 'tight');

% Close-up of the box c +- w about the pin on the axis through
% 2.25(cos 36, -sin 36), where it meets the top of the torus; this pin is
% the rightmost one in the left panel.
c = [2.25*cosd(36) -2.25*sind(36) 1.15];
w = [0.2 0.2 0.45];
ax2 = nexttile(t, [1 3]);
keep = all(abs(reshape(M(:, 1:9)', 3, 3, np) - c') < w', [1 2]);
keep = squeeze(keep);
patch(ax2, 'Vertices', vertices, 'Faces', faces(keep, :), ...
  'FaceVertexCData', lev(keep), 'FaceColor', 'flat', ...
  'EdgeColor', [0.15 0.15 0.15], 'LineWidth', 0.07, ...
  'CDataMapping', 'direct');
shade(ax2, cmap, [-20 20]);
cb = colorbar(ax2);
cb.Ticks = (1:nlev) + 0.5;
cb.TickLabels = string(0:nlev-1);
cb.TickLabelInterpreter = 'latex';
cb.Label.String = 'level';
cb.Label.Interpreter = 'latex';
cb.FontSize = 8;
clim(ax2, [1 nlev+1]);

% The box on the left panel, and an arrow from it to the close-up, drawn
% in the screen plane in front of the surface: the box is the projection
% of the box c +- w, and the arrow ends at the left edge of the close-up.
drawnow;
axis(ax1, 'manual');
[r, u, v] = screen_axes(ax1);
[sx, sy, sz] = ndgrid([-1 1], [-1 1], [-1 1]);
B = w .* [sx(:) sy(:) sz(:)];
a = max(abs(B*r'));
b = max(abs(B*u'));
o = c - (max(-(vertices - c)*v') + 0.1)*v;
[q1, s1] = figpoint(ax1, c);
q2 = figpoint(ax2, vertices(faces(keep, :), :));
len = (min(q2(:, 1)) - q1(1))/s1;
head = [5 1.8]/s1;
red = [0.85 0.1 0.1];
R = o + [-a -b; a -b; a b; -a b; -a -b]*[r; u];
line(ax1, R(:, 1), R(:, 2), R(:, 3), 'Color', red, 'LineWidth', 0.7, ...
  'Clipping', 'off');
A = o + [a 0; len - head(1) 0]*[r; u];
line(ax1, A(:, 1), A(:, 2), A(:, 3), 'Color', red, 'LineWidth', 0.7, ...
  'Clipping', 'off');
T = o + [len 0; len - head(1) head(2); len - head(1) -head(2)]*[r; u];
patch(ax1, 'Vertices', T, 'Faces', 1:3, 'FaceColor', red, ...
  'EdgeColor', 'none', 'FaceLighting', 'none', 'Clipping', 'off');

exportgraphics(fig, fullfile(figure_dir, 'wobbly_geometry.pdf'), ...
  'ContentType', 'image', 'Resolution', 600, 'BackgroundColor', 'white');
close(fig);


function [r, u, v] = screen_axes(ax)
% unit vectors of the screen's horizontal and vertical directions and of
% the viewing direction, for the camera of the axes ax
v = ax.CameraTarget - ax.CameraPosition;
v = v/norm(v);
r = cross(v, ax.CameraUpVector);
r = r/norm(r);
u = cross(r, v);
end

function [q, s] = figpoint(ax, P)
% figure coordinates, in pixels, of the points P (rows) shown in the 3-D
% axes ax, and the pixels per data unit s, for its orthographic camera
% and unit data aspect ratio: the plot box, centered at the camera
% target, fills the axes position
[r, u] = screen_axes(ax);
pos = getpixelposition(ax, true);
[bx, by, bz] = ndgrid(ax.XLim, ax.YLim, ax.ZLim);
B = [bx(:) by(:) bz(:)] - ax.CameraTarget;
s = min(pos(3)/(max(B*r') - min(B*r')), pos(4)/(max(B*u') - min(B*u')));
d = P - ax.CameraTarget;
q = pos(1:2) + pos(3:4)/2 + s*[d*r', d*u'];
end

function shade(ax, cmap, view_angles)
% direct color mapping: level l is row l+1 of the colormap
ax.Children(1).FaceVertexCData = ax.Children(1).FaceVertexCData + 1;
colormap(ax, cmap);
axis(ax, 'equal');
axis(ax, 'off');
% no ticks, so that the layout reserves no space for their hidden labels
set(ax, 'XTick', [], 'YTick', [], 'ZTick', []);
view(ax, view_angles(1), view_angles(2));
camlight(ax, 'headlight');
lighting(ax, 'flat');
material(ax, 'dull');
end
