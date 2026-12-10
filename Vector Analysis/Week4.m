%% Problem 6
clear; clc;

divF = 3; curlF = 0;
divG = 0; curlG = 2;
divH = divF + divG;
curlH = curlF + curlG;

Names = {'F';'G';'H'};
Div = [divF; divG; divH];
Curl = [curlF; curlG; curlH];
T = table(Names, Div, Curl)

[X,Y] = meshgrid(linspace(-1,1,15));
UF = 2*X; VF = Y;
UG = -Y; VG = X;
UH = UF+UG; VH = VF+VG;

c = 0.15;
figure;
subplot(1,3,1);
quiver(X,Y,c*UF,c*VF,0); axis equal; xlim([-1 1]); ylim([-1 1]);
xlabel('x'); ylabel('y'); title('F(x,y) = (2x,y)');

subplot(1,3,2);
quiver(X,Y,c*UG,c*VG,0); axis equal; xlim([-1 1]); ylim([-1 1]);
xlabel('x'); ylabel('y'); title('G(x,y) = (-y,x)');

subplot(1,3,3);
quiver(X,Y,c*UH,c*VH,0); axis equal; xlim([-1 1]); ylim([-1 1]);
xlabel('x'); ylabel('y'); title('H = F+G');

disp('G has zero divergence but nonzero curl.');
disp('F has zero curl but nonzero divergence.');
disp('div H = div F + div G, curl H = curl F + curl G, by linearity.');

%% Problem 7
clear; clc;

f = @(x,y) x.^2 .* exp(-2*x.^3 + y.^2 - x.*y);

figure;
fill([0 1 1],[0 0 1],[0.8 0.9 1]); hold on;
plot([0 1],[0 1],'k-','LineWidth',1.5);
xlabel('x'); ylabel('y'); axis equal; xlim([0 1]); ylim([0 1]);
title('A = \{x \leq y\}');

Inum = integral2(f,0,1,@(x) x,1);
fprintf('Inum = %.6f\n', Inum);

ft = @(x,y) f(x,y) .* (x<=y);

Nvals = [10 20 40 80];
SN = zeros(size(Nvals));
for k = 1:length(Nvals)
    N = Nvals(k);
    i = 1:N; j = 1:N;
    xm = (i-0.5)/N; ym = (j-0.5)/N;
    [Xm,Ym] = meshgrid(xm,ym);
    SN(k) = (1/N^2) * sum(sum(ft(Xm,Ym)));
end

err = abs(SN - Inum);
T2 = table(Nvals', SN', err', 'VariableNames', {'N','SN','absError'})

disp('As N increases the midpoint sum converges to Inum, and the error decreases.');
disp('Changing f on the diagonal x=y does not change the integral, since the diagonal is a compact null set.');
disp('It can change SN though, since some midpoints (i-0.5)/N fall exactly on x=y when i=j.');