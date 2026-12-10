%% Problem 6
clear; clc;

f6 = @(x1,x2) x2.*sqrt(x1);

[X1,X2] = meshgrid(linspace(0.001,2,200), linspace(0.001,2,200));
F = f6(X1,X2);

figure('Color','w');
surf(X1,X2,F); shading interp;
xlabel('x_1'); ylabel('x_2'); zlabel('f(x_1,x_2)');
title('Graph of f(x_1,x_2) = x_2 \surd x_1');

cvals = linspace(0.2, 2.6, 8);
figure('Color','w');
contour(X1,X2,F,cvals,'ShowText','on');
xlabel('x_1'); ylabel('x_2');
title('Level sets f^{-1}(\{c\})');
axis equal; grid on;

dfdx1 = @(x1,x2) x2./(2*sqrt(x1));
dfdx2 = @(x1,x2) sqrt(x1);

[Xg,Yg] = meshgrid(linspace(0.1,2,15), linspace(0.1,2,15));
U = dfdx1(Xg,Yg);
V = dfdx2(Xg,Yg);

figure('Color','w');
contour(X1,X2,F,cvals,'ShowText','on'); hold on;
quiver(Xg,Yg,U,V,'r');
xlabel('x_1'); ylabel('x_2');
title('Level sets and \nabla f');
axis equal; grid on;

disp('The gradient vectors are perpendicular to the level curves at every point,');
disp('and point in the direction of steepest increase of f.');

%% Problem 7
clear; clc;

f7 = @(x1,x2) x1.^2 + 3*x2.^2;
a = [1 1];

Df_a = [2*a(1), 6*a(2)];
ell = @(x1,x2) f7(a(1),a(2)) + Df_a(1)*(x1-a(1)) + Df_a(2)*(x2-a(2));

fprintf('Df(a) = [%g, %g]\n', Df_a(1), Df_a(2));
fprintf('l(x) = %g + %g*(x1-1) + %g*(x2-1)\n\n', f7(a(1),a(2)), Df_a(1), Df_a(2));

[Xp,Yp] = meshgrid(linspace(0.5,1.5,50), linspace(0.5,1.5,50));
Zf = f7(Xp,Yp);
Zl = ell(Xp,Yp);

figure('Color','w');
surf(Xp,Yp,Zf,'FaceAlpha',0.7,'FaceColor','b','EdgeColor','none'); hold on;
surf(Xp,Yp,Zl,'FaceAlpha',0.7,'FaceColor','r','EdgeColor','none');
xlabel('x_1'); ylabel('x_2'); zlabel('z');
legend('f','l','Location','best');
title('f and its linear approximation l at a=(1,1)');

tvals = [1e-1 1e-2 1e-3 1e-4];
quot = zeros(size(tvals));
for k = 1:length(tvals)
    t = tvals(k);
    h = t*[1 -1];
    xh = a + h;
    quot(k) = abs(f7(xh(1),xh(2)) - ell(xh(1),xh(2))) / norm(h);
end

T = table(tvals', quot', 'VariableNames', {'t','quotient'});
disp(T);

disp('As t -> 0 the quotient -> 0, confirming f is differentiable at a');
disp('with derivative Df(a), since the defining limit of differentiability holds.');