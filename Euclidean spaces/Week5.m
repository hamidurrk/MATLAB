%% MATLAB 1

clear; clc;

N = 1000;
n = (1:N)';
x1 = (1./n).*sin(pi*n/16) + (-1).^n;
x2 = (1./n).*cos(pi*n/32);
x = [x1 x2];

figure('Color','w');
plot(x1, x2, '.-', 'MarkerSize', 6); hold on;
plot(x1(end), x2(end), 'ro', 'MarkerFaceColor', 'r');
axis equal; grid on;
xlabel('x_1'); ylabel('x_2');
title(sprintf('Sequence x_n for n = 1,...,%d', N));

figure('Color','w');
subplot(2,1,1);
plot(n, x1, '.-'); grid on; xlabel('n'); ylabel('x_{1,n}');
subplot(2,1,2);
plot(n, x2, '.-'); grid on; xlabel('n'); ylabel('x_{2,n}');

fprintf('x_%d (even) = (%.6f, %.6f)\n', N, x1(end), x2(end));
fprintf('x_%d (odd)  = (%.6f, %.6f)\n', N-1, x1(end-1), x2(end-1));

fprintf(['\nThe sequence does not converge: the term keeps\n' ...
         'oscillating between (1,0) and (-1,0) forever.\n' ...
         'So the sequence has two accumulation points, approximately:\n' ...
         '(1,0)  along even n\n(-1,0) along odd n\n']);

%% MATLAB 2
clear; clc; close all;

Nmax = 12000;
n = (1:Nmax)';
y = [(1./n).*sin(pi*n/16), (1./n).*cos(pi*n/32)];
z = [(-1).^n, zeros(Nmax,1)];
x = y + z;

m = 1000;
Kvals = 100:100:10000;

Dy = zeros(size(Kvals));
Dz = zeros(size(Kvals));
Dx = zeros(size(Kvals));

for k = 1:length(Kvals)
    Dy(k) = DKm(y, Kvals(k), m);
    Dz(k) = DKm(z, Kvals(k), m);
    Dx(k) = DKm(x, Kvals(k), m);
end

figure('Color','w');
subplot(3,1,1);
plot(Kvals, Dy, 'o-'); grid on;
xlabel('K'); ylabel('D_{K,1000}(y_n)');
title('y_n');

subplot(3,1,2);
plot(Kvals, Dz, 'o-'); grid on;
xlabel('K'); ylabel('D_{K,1000}(z_n)');
title('z_n');

subplot(3,1,3);
plot(Kvals, Dx, 'o-'); grid on;
xlabel('K'); ylabel('D_{K,1000}(x_n)');
title('x_n');

fprintf('y_n: D_{K,1000} -> %.6f as K grows     => supports Cauchy\n', Dy(end));
fprintf('z_n: D_{K,1000} stays near %.6f        => does NOT support Cauchy\n', Dz(end));
fprintf('x_n: D_{K,1000} stays near %.6f        => does NOT support Cauchy\n', Dx(end));

function D = DKm(pts, K, m)
    idx = K:(K+m);
    idx = idx(idx <= size(pts,1));
    P = pts(idx,:);
    Dmat = squareform(pdist(P));
    D = max(Dmat(:));
end