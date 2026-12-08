function plot_balance(outfile)
% Figure 4.1 of the paper (Section 4.3): a target x on the 2:1 balanced
% warped torus of Section 5.4.1, refined toward the source with n = 1
% (geom_torus_adaptive in examples/programs/ex_geom.f90, 567 patches).
% A patch of level l has the cutoff delta_l = 0.8 h/2^l (eta = 0.4), with h
% computed as in lap_green from the patch sizes times 2^l (h = 0.9756,
% delta_0 = 0.7805, as in lap_green for p >= 6).  N_x is the set of the
% patches whose distance from x is less than half their cutoff, the
% patches that require reconciliation at x: a patch of level j belongs to
% N_x if part of it lies within the distance delta_(j+1) of x.  The target
% is a point inside a patch of level 4 that touches patches of the levels
% 3 and 5, such that the finest level in N_x is 5 (a patch of level 5
% within delta_6) and patches of level 3 lie in N_x (within delta_4).
% Seen along the normal at x, the patches are colored by level, and the
% thick line, labeled N_x, is the boundary of N_x.  No circles about x are
% drawn, since each cutoff belongs to a patch.  As every figure of the
% paper, it is drawn at its printed size with 8 pt text and 7 pt
% annotations: 0.6 of the text width (3.08 in, after exportgraphics crops
% the margins of the window), so that the patches, without the colorbar,
% take about 0.45 of the text width, as one panel of the other figures.
if nargin < 1
    outfile = fullfile(fileparts(mfilename('fullpath')), '..', '..', ...
        'docs', 'figures', 'balance.pdf');
end
n = 1;
d = 0.05;
[P, lv] = base_mesh([6*n 12*n]);

% the source at the distance d inside the surface
[x0, Xs, Xt] = torus(0.5, 0.3);
nrm = cross(Xs, Xt);
nrm = nrm/norm(nrm);
if dot(nrm, x0 - [cos(0.3) sin(0.3) 0]) < 0
    nrm = -nrm;
end
src = x0 - d*nrm;

% divide a patch while its diameter exceeds r/n, r its distance from the
% source, then balance 2:1
while true
    [~, rad, dist] = leaf_info(P, src);
    split = 2*rad > dist/n;
    if ~any(split)
        break
    end
    [P, lv] = divide(P, lv, split);
end
[P, lv] = balance(P, lv, @(P, lv) touching(P, lv));
h = mesh_size(P, lv);
delta = @(l) 0.8*h*2.^(-l);
fprintf('patches %d, h = %.4f, delta_0 = %.4f\n', numel(lv), h, delta(0));

% the target: a point well inside a patch of level 4 that touches patches
% of the levels 3 and 5 (barycentric coordinates between 0.1 and 0.7),
% within delta_6 of a patch of level 5 and within delta_4 of a patch of
% level 3; of these points, the one farthest inside both distances,
% relative to them
X = sample_points(P, 24);
[c, rad] = leaf_info(P, src);
[a, b] = meshgrid(0:48);
L = [a(:) b(:) 48 - a(:) - b(:)]/48;
keep = min(L, [], 2) >= 0.1 & max(L, [], 2) <= 0.7;
W = L(keep, 1:2);
best = -inf;
for j = find(lv == 4)'
    k = find(vecnorm(c - c(j, :), 2, 2) < 1.1*(rad + rad(j)));
    k = k(k ~= j);
    t = arrayfun(@(i) touch2(P(:, :, j), P(:, :, i)) || ...
        touch2(P(:, :, i), P(:, :, j)), k);
    if ~(any(lv(k(t)) == 3) && any(lv(k(t)) == 5))
        continue
    end
    A = P(:, :, j);
    S = A(1, :) + W(:, 1)*(A(2, :) - A(1, :)) + W(:, 2)*(A(3, :) - A(1, :));
    Y = torus(S);
    for i = 1:size(Y, 1)
        dj = point_dist(X, Y(i, :));
        if max(lv(dj < delta(lv + 1))) ~= 5
            continue
        end
        score = min(1 - min(dj(lv == 5))/delta(6), 1 - min(dj(lv == 3))/delta(4));
        if score > best
            best = score;
            x = Y(i, :);
            sx = S(i, 1);
            tx = S(i, 2);
        end
    end
end
dx = point_dist(X, x);
inN = dx < delta(lv + 1);
fprintf(['relative margin %.3f (level 5 at %.2f delta_6, level 3 at %.2f ' ...
    'delta_4); N_x: %d patches, levels %s\n'], best, ...
    min(dx(lv == 5))/delta(6), min(dx(lv == 3))/delta(4), nnz(inN), ...
    mat2str(lv(inN)'));
fprintf('patches whose cutoff reaches x: %d\n', nnz(dx < delta(lv)));
for l = 3:5
    fprintf('level %d: %d patches within delta_%d of x\n', l, ...
        nnz(lv == l & dx < delta(l + 1)), l + 1);
end
for l = 3:5
    fprintf('level %d: mean diameter %.4f\n', l, 2*mean(rad(lv == l)));
end

% the view along the normal at x
[~, Xs, Xt] = torus(sx, tx);
nx = cross(Xs, Xt);
nx = nx/norm(nx);
e1 = Xt - dot(Xt, nx)*nx;
e1 = e1/norm(e1);
e2 = cross(nx, e1);
proj = @(Y) [(Y - x)*e1', (Y - x)*e2'];

% the outline of N_x and a window that holds it
B = outline(P, inN);
lo = min(B, [], 1);
hi = max(B, [], 1);
lim = [lo; hi] + max(hi - lo)*[-0.06 -0.06; 0.06 0.06];

% a color for each level
color = [0.85 0.85 0.85; 0.75 0.75 0.75; 0.80 0.72 0.88;
    0.62 0.78 0.93; 0.99 0.78 0.55; 0.72 0.88 0.60];
fig = figure('Units', 'inches', 'Position', [1 1 3.75 2.77]);
theme(fig, 'light');
ax = axes(fig);
hold(ax, 'on');
ax.Toolbar.Visible = 'off';
near = find(vecnorm(c - x, 2, 2) - rad < 1.5*max(abs(lim(:))));
shown = false(size(near));
for k = 1:numel(near)
    j = near(k);
    Q = proj(torus(edge_points(P(:, :, j), 16)));
    shown(k) = any(Q(:, 1) >= lim(1, 1) & Q(:, 1) <= lim(2, 1) & ...
        Q(:, 2) >= lim(1, 2) & Q(:, 2) <= lim(2, 2));
    if shown(k)
        patch(ax, Q(:, 1), Q(:, 2), color(lv(j) + 1, :), ...
            'EdgeColor', [0.4 0.4 0.4], 'LineWidth', 0.3);
    end
end
plot(ax, B(:, 1), B(:, 2), 'k-', 'LineWidth', 1.2);
% the label of N_x inside it, at the center of its patches of level 3
Z = zeros(0, 2);
for jj = find(inN & lv == 3)'
    Z = [Z; proj(torus(P(:, :, jj)))]; %#ok<AGROW>
end
z = mean(Z, 1);
text(ax, z(1), z(2), '$\mathcal{N}_{\mbox{\boldmath$x$}}$', ...
    'Interpreter', 'latex', 'FontSize', 8, 'BackgroundColor', 'w', ...
    'Margin', 0.5, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle');
plot(ax, 0, 0, 'k.', 'MarkerSize', 9);
text(ax, 0.1*delta(5), 0.1*delta(5), '\boldmath$x$', ...
    'Interpreter', 'latex', 'FontSize', 8, 'VerticalAlignment', 'bottom');
axis(ax, 'equal');
axis(ax, 'off');
xlim(ax, lim(:, 1)');
ylim(ax, lim(:, 2)');
lw = unique(lv(near(shown)))';
% each level repeated, so that the colorbar has sharp steps when a viewer
% interpolates its image
colormap(fig, repelem(color(lw + 1, :), 64, 1));
cb = colorbar(ax);
clim(ax, [0 numel(lw)]);
cb.Ticks = (1:numel(lw)) - 0.5;
cb.TickLabels = string(lw);
cb.TickLabelInterpreter = 'latex';
cb.FontSize = 8;
cb.Label.String = 'level';
cb.Label.Interpreter = 'latex';
if ~isfolder(fileparts(outfile))
    mkdir(fileparts(outfile));
end
exportgraphics(fig, outfile, 'ContentType', 'vector');

    function B = outline(P, in)
        % the boundary of the union of the patches of N_x, seen along the
        % normal at x, as curves separated by NaN; the union is formed in
        % the parameter plane, where the patches are exact triangles
        U = polyshape();
        for jj = find(in)'
            V = P(:, :, jj);
            V = V - 2*pi*round((V - [sx tx])/(2*pi));
            U = union(U, polyshape(V(:, 1), V(:, 2)));
        end
        B = zeros(0, 2);
        for r = 1:numboundaries(U)
            [bs, bt] = boundary(U, r);
            V = [bs bt];
            if norm(V(1, :) - V(end, :)) > 0
                V(end + 1, :) = V(1, :);
            end
            u = (0:15)'/16;
            Sb = zeros(0, 2);
            for ii = 1:size(V, 1) - 1
                Sb = [Sb; V(ii, :) + u*(V(ii + 1, :) - V(ii, :))]; %#ok<AGROW>
            end
            Sb = [Sb; V(end, :)];
            B = [B; proj(torus(Sb)); NaN NaN]; %#ok<AGROW>
        end
    end
end

function [X, Xs, Xt] = torus(s, t)
% the warped torus: minor radius 1/2 + 0.065 cos(5t + 3s), major radius 1;
% the parameters are s and t, or the rows (s, t) of s
if nargin == 1
    t = s(:, 2);
    s = s(:, 1);
end
s = s(:);
t = t(:);
ph = 5*t + 3*s;
f = 0.5 + 0.065*cos(ph);
fs = -0.065*3*sin(ph);
ft = -0.065*5*sin(ph);
rho = 1 + f.*cos(s);
X = [rho.*cos(t), rho.*sin(t), f.*sin(s)];
rs = fs.*cos(s) - f.*sin(s);
rt = ft.*cos(s);
Xs = [rs.*cos(t), rs.*sin(t), fs.*sin(s) + f.*cos(s)];
Xt = [rt.*cos(t) - rho.*sin(t), rt.*sin(t) + rho.*cos(t), ft.*sin(s)];
end

function [P, lv] = base_mesh(nuv)
% two triangles per parameter rectangle, as in drq_startorus_skel,
% shifted by half a rectangle as in geom_torus_adaptive
du = 2*pi/nuv(1);
dv = 2*pi/nuv(2);
P = zeros(3, 2, 2*prod(nuv));
k = 0;
for iu = 1:nuv(1)
    s0 = 2*pi - (iu - 1)*du + du/2;
    s1 = s0 - du;
    for iv = 1:nuv(2)
        t0 = (iv - 1)*dv + dv/2;
        t1 = t0 + dv;
        P(:, :, k + 1) = [s0 t0; s1 t0; s0 t1];
        P(:, :, k + 2) = [s1 t1; s0 t1; s1 t0];
        k = k + 2;
    end
end
lv = zeros(size(P, 3), 1);
end

function h = mesh_size(P, lv)
% twice the largest distance from a vertex to the centroid of the
% vertices, times 2^level, averaged over the patches (as in lap_green)
np = size(P, 3);
V = torus(reshape(P(:, 1, :), [], 1), reshape(P(:, 2, :), [], 1));
V = reshape(V', 3, 3, np);
c = mean(V, 2);
r = squeeze(max(vecnorm(V - c, 2, 1), [], 2));
h = 2*mean(r.*2.^lv);
end

function [cen, rad, dist] = leaf_info(P, src)
% the image of the parameter centroid, the largest distance from it among
% the vertices, edge midpoints, and centroid, and the smallest distance of
% these points from src
np = size(P, 3);
M = (P + P([2 3 1], :, :))/2;
G = mean(P, 1);
S = cat(1, P, M, G);
X = torus(reshape(S(:, 1, :), [], 1), reshape(S(:, 2, :), [], 1));
X = permute(reshape(X', 3, 7, np), [2 1 3]);
cen = squeeze(X(7, :, :))';
rad = squeeze(max(vecnorm(X - X(7, :, :), 2, 2), [], 1));
dist = squeeze(min(vecnorm(X - reshape(src, 1, 3), 2, 2), [], 1));
end

function [P, lv] = divide(P, lv, split)
% divide the patches marked by split into four by their edge midpoints in
% the parameter plane
Q = P(:, :, split);
m = (Q + Q([2 3 1], :, :))/2;
C = cat(3, [Q(1, :, :); m(1, :, :); m(3, :, :)], ...
    [m(1, :, :); Q(2, :, :); m(2, :, :)], ...
    [m(3, :, :); m(2, :, :); Q(3, :, :)], m);
P = cat(3, P(:, :, ~split), C);
lv = [lv(~split); repmat(lv(split) + 1, 4, 1)];
end

function [P, lv] = balance(P, lv, rule)
% divide the coarser patch of every pair that violates the rule
while true
    split = rule(P, lv);
    if ~any(split)
        break
    end
    [P, lv] = divide(P, lv, split);
end
end

function split = touching(P, lv)
% 2:1 balance: patches whose levels differ by two or more do not touch
[cen, rad] = leaf_info(P, [0 0 0]);
split = false(numel(lv), 1);
for i = 1:numel(lv)
    j = find(lv >= lv(i) + 2 & vecnorm(cen - cen(i, :), 2, 2) < ...
        rad + rad(i) + 1e-9);
    for k = j'
        if touch2(P(:, :, i), P(:, :, k))
            split(i) = true;
            break
        end
    end
end
end

function tf = touch2(A, B)
% whether two parameter triangles touch, up to periods 2*pi
tf = false;
for a = -1:1
    for b = -1:1
        Bs = B + 2*pi*[a b];
        for v = 1:3
            for e = 1:3
                p = A(e, :);
                q = A(mod(e, 3) + 1, :);
                u = min(max(dot(Bs(v, :) - p, q - p)/dot(q - p, q - p), 0), 1);
                if norm(Bs(v, :) - p - u*(q - p)) < 1e-10
                    tf = true;
                    return
                end
            end
        end
    end
end
end

function X = sample_points(P, m)
% the points of every patch on a grid with m intervals per edge in the
% parameter plane, X(:, :, j) for patch j
np = size(P, 3);
X = zeros((m + 1)*(m + 2)/2, 3, np);
for j = 1:np
    X(:, :, j) = torus(interior_points(P(:, :, j), m));
end
end

function d = point_dist(X, x)
% the distance from x to every patch, from its sample points X
d = squeeze(min(vecnorm(X - x, 2, 2), [], 1));
end

function S = interior_points(A, m)
% the points of the parameter triangle A on a grid with m intervals per
% edge, as rows (s, t)
[i, j] = meshgrid(0:m);
keep = i + j <= m;
u = i(keep)/m;
v = j(keep)/m;
S = A(1, :) + u*(A(2, :) - A(1, :)) + v*(A(3, :) - A(1, :));
end

function S = edge_points(A, m)
% m points on each edge of the parameter triangle A, as rows (s, t)
u = (0:m - 1)'/m;
S = [A(1, :) + u*(A(2, :) - A(1, :)); A(2, :) + u*(A(3, :) - A(2, :));
    A(3, :) + u*(A(1, :) - A(3, :))];
end
