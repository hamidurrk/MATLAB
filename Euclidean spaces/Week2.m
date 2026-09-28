%% MATLAB 1

clear; clc;

% Starting with N = 1000 grid points
N = 1000;
x = linspace(0, 1, N);

f = x.^2 + x.^4;
g = exp(2) * sin(x);

diffFG = abs(f - g);

% (a) L1 distance
d1 = trapz(x, diffFG);

% (b) L2 distance
d2 = sqrt(trapz(x, diffFG.^2));

% (c) L_infinity distance
dinf = max(diffFG);

fprintf('--- Results with N = %d grid points ---\n', N);
fprintf('d1(f,g)   = %.8f\n', d1);
fprintf('d2(f,g)   = %.8f\n', d2);
fprintf('dinf(f,g) = %.8f\n', dinf);

figure('Color','w');
plot(x, f, 'b-', 'LineWidth', 1.5); hold on;
plot(x, g, 'r-', 'LineWidth', 1.5);
xlabel('x'); ylabel('value');
legend('f(x) = x^2+x^4', 'g(x) = e^2 sin(x)', 'Location', 'best');
title('f and g on [0,1]');
grid on;

% how the approximation improves as N increases
Ns = [10, 25, 50, 100, 250, 500, 1000, 5000, 10000, 50000];
d1_vals   = zeros(size(Ns));
d2_vals   = zeros(size(Ns));
dinf_vals = zeros(size(Ns));

for i = 1:length(Ns)
    xn = linspace(0, 1, Ns(i));
    fn = xn.^2 + xn.^4;
    gn = exp(2) * sin(xn);
    dn = abs(fn - gn);

    d1_vals(i)   = trapz(xn, dn);
    d2_vals(i)   = sqrt(trapz(xn, dn.^2));
    dinf_vals(i) = max(dn);
end

fprintf('%8s %14s %14s %14s\n', 'N', 'd1', 'd2', 'dinf');
for i = 1:length(Ns)
    fprintf('%8d %14.8f %14.8f %14.8f\n', Ns(i), d1_vals(i), d2_vals(i), dinf_vals(i));
end

figure('Color','w');
subplot(1,3,1);
semilogx(Ns, d1_vals, '-o'); xlabel('N'); ylabel('d_1'); title('Convergence of d_1'); grid on;
subplot(1,3,2);
semilogx(Ns, d2_vals, '-o'); xlabel('N'); ylabel('d_2'); title('Convergence of d_2'); grid on;
subplot(1,3,3);
semilogx(Ns, dinf_vals, '-o'); xlabel('N'); ylabel('d_\infty'); title('Convergence of d_\infty'); grid on;



%% MATLAB 2
clear; clc; close all;

% (a) values of p
p_lin = linspace(1, 2, 50);        % 50 equally spaced values in [1,2]
k     = 1:49;
p_pow = 2.^(k+1);                  % 49 values: 2^2, 2^3, ..., 2^50

p_values = [p_lin, p_pow, Inf];    % 50 + 49 + 1 = 100 values total, ending at Inf

numFrames = length(p_values);
fprintf('Total number of p-values / frames: %d\n', numFrames);

% (b) unit circle for each case of p
theta = linspace(0, 2*pi, 400);

fig = figure('Color', 'w', 'Position', [100 100 640 640]);
axLim = 1.6;

for i = 1:numFrames
    p = p_values(i);
    [x, y] = unitCirclePoints(p, theta);

    clf(fig);
    plot(x, y, 'b-', 'LineWidth', 2); hold on;
    plot(0, 0, 'k+', 'MarkerSize', 8, 'LineWidth', 1.5);
    axis equal;
    xlim([-axLim axLim]); ylim([-axLim axLim]);
    grid on;
    xlabel('x'); ylabel('y');
    if isinf(p)
        title('Unit circle S_1(0) of (R^2, d_p),  p = \infty');
    else
        title(sprintf('Unit circle S_1(0) of (R^2, d_p),  p = %.4f', p));
    end
    drawnow;
end

% (c) Compile all figures 
vw = VideoWriter('unit_circles_dp.mp4', 'MPEG-4');
vw.FrameRate = 25;              % 100 frames @ 25 fps = 4 seconds
open(vw);

for i = 1:numFrames
    p = p_values(i);
    [x, y] = unitCirclePoints(p, theta);

    clf(fig);
    plot(x, y, 'b-', 'LineWidth', 2); hold on;
    plot(0, 0, 'k+', 'MarkerSize', 8, 'LineWidth', 1.5);
    axis equal;
    xlim([-axLim axLim]); ylim([-axLim axLim]);
    grid on;
    xlabel('x'); ylabel('y');
    if isinf(p)
        title('Unit circle S_1(0) of (R^2, d_p),  p = \infty');
    else
        title(sprintf('Unit circle S_1(0) of (R^2, d_p),  p = %.4f', p));
    end
    drawnow;

    frame = getframe(fig);
    writeVideo(vw, frame);
end

close(vw);
close(fig);
disp('Video saved as unit_circles_dp.mp4');

function [x, y] = unitCirclePoints(p, theta)
    c = cos(theta);
    s = sin(theta);

    if isinf(p)
        r = 1 ./ max(abs(c), abs(s));
    else
        r = 1 ./ (abs(c).^p + abs(s).^p).^(1/p);
    end

    x = r .* c;
    y = r .* s;
end