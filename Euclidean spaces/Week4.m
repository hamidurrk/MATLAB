%% MATLAB 1

clear; clc;

sites = {'18°32''7"N 31°49''50"E', ...
         '53°42''01"N 6°46''00"W', ...
         '33°57''01"N 105°18''51"W'};

names = {'Temple of Amun, Egypt (c. 1450 BC)', ...
         'Teltown, Ireland (AD 740)', ...
         'Roswell, New Mexico (1947)'};

n = numel(sites);
phi = zeros(1,n);
lambda = zeros(1,n);
for i = 1:n
    [phi(i), lambda(i)] = dms2geo(sites{i});
end

mi2km = 1.609344;
R_max = 3963 * mi2km;
R_min = 3950 * mi2km;
R_avg = (R_max + R_min) / 2;

D_min = zeros(n);
D_avg = zeros(n);
D_max = zeros(n);
for i = 1:n
    for j = 1:n
        D_min(i,j) = greatCircleDist(phi(i), lambda(i), phi(j), lambda(j), R_min);
        D_avg(i,j) = greatCircleDist(phi(i), lambda(i), phi(j), lambda(j), R_avg);
        D_max(i,j) = greatCircleDist(phi(i), lambda(i), phi(j), lambda(j), R_max);
    end
end

for i = 1:n
    for j = i+1:n
        fprintf('%s <-> %s:\n', names{i}, names{j});
        fprintf('  using R_min = %.3f km : %.2f km\n', R_min, D_min(i,j));
        fprintf('  using R_avg = %.3f km : %.2f km\n', R_avg, D_avg(i,j));
        fprintf('  using R_max = %.3f km : %.2f km\n\n', R_max, D_max(i,j));
    end
end

function [phi, lambda] = dms2geo(str)
    nums = regexp(str, '\d+\.?\d*', 'match');
    dirs = regexp(str, '[NSEWnsew]', 'match');

    latDeg = str2double(nums{1}) + str2double(nums{2})/60 + str2double(nums{3})/3600;
    if upper(dirs{1}) == 'S'
        latDeg = -latDeg;
    end

    lonDeg = str2double(nums{4}) + str2double(nums{5})/60 + str2double(nums{6})/3600;
    if upper(dirs{2}) == 'W'
        lonDeg = -lonDeg;
    end

    phi = deg2rad(latDeg);
    lambda = deg2rad(lonDeg);
end

function d = greatCircleDist(phi1, lambda1, phi2, lambda2, r)
    dphi = phi2 - phi1;
    dlambda = lambda2 - lambda1;
    a = sin(dphi/2)^2 + cos(phi1)*cos(phi2)*sin(dlambda/2)^2;
    a = min(1, max(0, a));
    c = 2*asin(sqrt(a));
    d = r * c;
end

%% MATLAB 2

clear; clc;

mu1 = [2 3];
mu2 = [-2 3];
Sigma = [1 1.5; 1.5 3];

rng(0);
A1 = mvnrnd(mu1, Sigma, 100);
A2 = mvnrnd(mu2, Sigma, 100);

figure('Color','w');
plot(A1(:,1), A1(:,2), 'b.', 'MarkerSize', 10); hold on;
plot(A2(:,1), A2(:,2), 'r.', 'MarkerSize', 10);
axis equal; grid on;
xlabel('x_1'); ylabel('x_2');
legend('A_1', 'A_2', 'Location', 'best');
title('Samples A_1 and A_2');

D = pdist2(A1, A2);
[d12, idx] = min(D(:));
[i1, i2] = ind2sub(size(D), idx);
x = A1(i1,:);
y = A2(i2,:);

fprintf('d(A1,A2) = %.6f\n', d12);
fprintf('x = (%.4f, %.4f) in A1\n', x(1), x(2));
fprintf('y = (%.4f, %.4f) in A2\n', y(1), y(2));

D1 = pdist2(A1, A1);
[diam1, idx1] = max(D1(:));
[p1, p2] = ind2sub(size(D1), idx1);
u1 = A1(p1,:);
v1 = A1(p2,:);

D2 = pdist2(A2, A2);
[diam2, idx2] = max(D2(:));
[q1, q2] = ind2sub(size(D2), idx2);
u2 = A2(q1,:);
v2 = A2(q2,:);

fprintf('\ndiam(A1) = %.6f\n', diam1);
fprintf('realized by (%.4f, %.4f) and (%.4f, %.4f)\n', u1(1), u1(2), v1(1), v1(2));

fprintf('\ndiam(A2) = %.6f\n', diam2);
fprintf('realized by (%.4f, %.4f) and (%.4f, %.4f)\n', u2(1), u2(2), v2(1), v2(2));

plot([x(1) y(1)], [x(2) y(2)], 'k-', 'LineWidth', 1.5);
plot([u1(1) v1(1)], [u1(2) v1(2)], 'b--', 'LineWidth', 1.5);
plot([u2(1) v2(1)], [u2(2) v2(2)], 'r--', 'LineWidth', 1.5);
legend('A_1', 'A_2', 'd(A_1,A_2)', 'diam(A_1)', 'diam(A_2)', 'Location', 'best');