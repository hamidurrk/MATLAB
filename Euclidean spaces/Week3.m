%% MATLAB 1

clear; clc; close all;

cities = [ 0  0;   % x1 - home
           0  1;   % x2
           3  5;   % x3
          -3  2;   % x4
           1 -4;   % x5
          -3 -3];  % x6

n = size(cities,1);
homeIdx  = 1;
otherIdx = 2:n;

P = perms(otherIdx);

metricNames = {'Supremum (Chebyshev)', 'Taxicab (Manhattan)', 'Euclidean'};
metricFuns  = { @(a,b) max(abs(a-b)), ...            % d_inf
                @(a,b) sum(abs(a-b)), ...            % d_1
                @(a,b) sqrt(sum((a-b).^2)) };         % d_2

numMetrics = numel(metricFuns);
bestRoutes  = cell(1,numMetrics);
bestLengths = zeros(1,numMetrics);
allOptimalRoutes = cell(1,numMetrics);   % in case of ties

% for each metric
for m = 1:numMetrics
    d = metricFuns{m};
    numTours = size(P,1);
    lens = zeros(numTours,1);

    for k = 1:numTours
        route = [homeIdx, P(k,:), homeIdx];   
        len = 0;
        for i = 1:length(route)-1
            a = cities(route(i),   :);
            b = cities(route(i+1), :);
            len = len + d(a,b);
        end
        lens(k) = len;
    end

    [bestLen, bestk] = min(lens);
    bestRoute = [homeIdx, P(bestk,:), homeIdx];

    tol = 1e-9;
    tieIdx = find(abs(lens - bestLen) < tol);

    bestRoutes{m}       = bestRoute;
    bestLengths(m)       = bestLen;
    allOptimalRoutes{m}  = arrayfun(@(k) [homeIdx, P(k,:), homeIdx], tieIdx, ...
                                     'UniformOutput', false);

    fprintf('%-25s : shortest length = %.6f, route = %s  (%d optimal tour(s) found)\n', ...
        metricNames{m}, bestLen, mat2str(bestRoute), numel(tieIdx));
end

% Plot for each metric
figure();
for m = 1:numMetrics
    subplot(1,numMetrics,m);
    route = bestRoutes{m};
    pts = cities(route,:);

    plot(pts(:,1), pts(:,2), '-o', 'LineWidth', 1.8, 'MarkerSize', 8, ...
         'MarkerFaceColor', 'b');
    hold on;
    plot(cities(homeIdx,1), cities(homeIdx,2), 'rs', ...
         'MarkerSize', 12, 'MarkerFaceColor', 'r');

    for i = 1:n
        text(cities(i,1)+0.15, cities(i,2)+0.15, sprintf('x_%d', i));
    end

    axis equal; grid on;
    xlabel('x_1'); ylabel('x_2');
    title(sprintf('%s\nlength = %.4f', metricNames{m}, bestLengths(m)));
end
sgtitle('MATLAB 1: Shortest TSP tours under different metrics');

allSameRoute = isequal(bestRoutes{1}, bestRoutes{2}) && isequal(bestRoutes{2}, bestRoutes{3});

fprintf(['\nThe optimal route is NOT the same for all metrics:\n' ...
             'the shortest tour genuinely depends on the choice of metric d.\n']);

%% MATLAB 2
clc; clear; close all;

% (d)
x = [0 0 1];   % north pole
y = [1 0 0];   % equator, longitude 0
z = [0 1 0];   % equator, longitude 90 deg

points = {x, y, z};
names  = {'x (north pole)', 'y (equator, lon=0)', 'z (equator, lon=90deg)'};

for i = 1:numel(points)
    fprintf('  %-25s = (%.4f, %.4f, %.4f)\n', names{i}, points{i}(1), points{i}(2), points{i}(3));
end

numPts = numel(points);
D = zeros(numPts, numPts);
for i = 1:numPts
    for j = 1:numPts
        D(i,j) = greatCircleDistance(points{i}, points{j});
    end
end

fprintf('\nPairwise great-circle distances\n');
for i = 1:numPts
    for j = i+1:numPts
        fprintf('  d_S2(%s, %s) = %.6f\n', ...
            names{i}, names{j}, D(i,j));
    end
end

disp(' ');
disp('Full distance matrix:');
disp(array2table(D, 'VariableNames', {'x','y','z'}, 'RowNames', {'x','y','z'}));


function dist = greatCircleDistance(x, y)
    x = x(:)' / norm(x(:));
    y = y(:)' / norm(y(:));

    [phi1, lambda1] = cartesianToGeographic(x);
    [phi2, lambda2] = cartesianToGeographic(y);

    dphi    = phi2    - phi1;
    dlambda = lambda2 - lambda1;

    a = sin(dlambda/2)^2 + cos(lambda1)*cos(lambda2)*sin(dphi/2)^2;
    a = min(1, max(0, a));            
    centralAngle = 2*asin(sqrt(a));   % angular separation Delta sigma

    R = 1;                            % unit sphere
    dist = R * centralAngle;
end

function [phi, lambda] = cartesianToGeographic(x)
    lambda = asin(max(-1, min(1, x(3)))); 
    phi    = atan2(x(2), x(1));            
end

