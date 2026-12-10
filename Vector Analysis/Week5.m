%% Problem 6
clear; clc;

f = @(x,y) exp(-(x.^2+2*y.^2));

[X,Y] = meshgrid(linspace(-1,1,300));
Z = f(X,Y);

figure;
levels = 0.1:0.1:0.9;
[C,h] = contour(X,Y,Z,levels);
clabel(C,h);
hold on;
theta = linspace(0,2*pi,200);
plot(cos(theta), sin(theta), 'r-', 'LineWidth', 1.5);
axis equal; xlabel('x'); ylabel('y');
title('Level curves of f and boundary of D');

Icart = integral2(f, -1, 1, @(x) -sqrt(1-x.^2), @(x) sqrt(1-x.^2));

fpolar = @(theta,r) exp(-(r.*cos(theta)).^2 - 2*(r.*sin(theta)).^2) .* r;
Ipolar = integral2(fpolar, 0, 2*pi, 0, 1);

fprintf('I (Cartesian) = %.6f\n', Icart);
fprintf('I (polar)     = %.6f\n', Ipolar);

fnoarea = @(theta,r) exp(-(r.*cos(theta)).^2 - 2*(r.*sin(theta)).^2);
J = integral2(fnoarea, 0, 2*pi, 0, 1);
fprintf('J = %.6f\n', J);

disp('J omits the polar area factor r, so it is not the area integral over D.');
disp('J overweights small r, where f is largest, so J > I.');

%% Problem 7
clear; clc;

gx = @(t) t; gy = @(t) t.^2; dgx = @(t) ones(size(t)); dgy = @(t) 2*t;
ex = @(u) u.^2; ey = @(u) u.^4; dex = @(u) 2*u; dey = @(u) 4*u.^3;
fcn = @(x,y) 1+x;
speed_g = @(t) sqrt(dgx(t).^2+dgy(t).^2);
speed_e = @(u) sqrt(dex(u).^2+dey(u).^2);

tm = 0:0.1:1;
tt = linspace(0,1,200);

figure;
subplot(1,2,1);
plot(gx(tt), gy(tt)); hold on;
plot(gx(tm), gy(tm), 'ro');
quiver(gx(tm), gy(tm), dgx(tm), dgy(tm));
axis equal; xlim([0 1.2]); ylim([0 1.2]);
xlabel('x'); ylabel('y'); title('\gamma(t) = (t,t^2)');

subplot(1,2,2);
plot(ex(tt), ey(tt)); hold on;
plot(ex(tm), ey(tm), 'ro');
quiver(ex(tm), ey(tm), dex(tm), dey(tm));
axis equal; xlim([0 1.2]); ylim([0 1.2]);
xlabel('x'); ylabel('y'); title('\eta(u) = (u^2,u^4)');

disp('Speeds of gamma at t = 0:0.1:1'); disp(speed_g(tm));
disp('Speeds of eta at u = 0:0.1:1'); disp(speed_e(tm));

Iref = integral(@(t) fcn(gx(t),gy(t)).*speed_g(t), 0, 1);

Nvals = [20 40 80 160];
Igamma = zeros(size(Nvals)); Ieta = zeros(size(Nvals));
for k = 1:length(Nvals)
    N = Nvals(k);
    t = linspace(0,1,N+1);
    Igamma(k) = trapz(t, fcn(gx(t),gy(t)).*speed_g(t));
    u = linspace(0,1,N+1);
    Ieta(k) = trapz(u, fcn(ex(u),ey(u)).*speed_e(u));
end

errG = abs(Igamma-Iref);
errE = abs(Ieta-Iref);
T = table(Nvals', Igamma', errG', Ieta', errE', ...
    'VariableNames', {'N','Igamma','errGamma','Ieta','errEta'})

Ig_nospeed = 1.5;
Ie_nospeed = 4/3;
fprintf('int f(gamma(t)) dt = %.6f\n', Ig_nospeed);
fprintf('int f(eta(u)) du   = %.6f\n', Ie_nospeed);
disp('These differ: without the speed factor, dt and du are not matching arc-length elements.');

phi = @(u) u.^2; dphi = @(u) 2*u;
uu = linspace(0,1,5);
fprintf('max|eta - gamma(phi)| = %.2e\n', max(abs([ex(uu)-gx(phi(uu)), ey(uu)-gy(phi(uu))])));
fprintf('max|speed_e - speed_g(phi).*dphi| = %.2e\n', max(abs(speed_e(uu) - speed_g(phi(uu)).*dphi(uu))));

disp('eta(u) = gamma(phi(u)) with phi(u)=u^2. Substituting t=phi(u), dt=phi''(u)du,');
disp('and speed_e(u) = speed_g(phi(u))*phi''(u) by the chain rule, so I_gamma = I_eta.');