%% Problem 6
clear; clc;

g = @(x,y) (x.^2+y.^2)/2;
Nx = @(x,y) -x./sqrt(x.^2+y.^2+1);
Ny = @(x,y) -y./sqrt(x.^2+y.^2+1);
Nz = @(x,y) 1./sqrt(x.^2+y.^2+1);
speed6 = @(x,y) sqrt(x.^2+y.^2+1);

disp('r_x x r_y = (-x,-y,1), ||r_x x r_y|| = sqrt(x^2+y^2+1)');
disp('n = (-x,-y,1)/sqrt(x^2+y^2+1)');
disp('Area(S) = integral over D of sqrt(x^2+y^2+1) dA');

[Xs,Ys] = meshgrid(linspace(-1,1,41));
Zs = g(Xs,Ys);

figure;
surf(Xs,Ys,Zs); hold on;
[Xc,Yc] = meshgrid(linspace(-1,1,7));
Zc = g(Xc,Yc);
quiver3(Xc,Yc,Zc,0.35*Nx(Xc,Yc),0.35*Ny(Xc,Yc),0.35*Nz(Xc,Yc),0);
axis equal; xlabel('x'); ylabel('y'); zlabel('z');
title('S with upward unit normals (arrow length 0.35)');

AreaS = integral2(speed6, -1, 1, -1, 1);
AreaD = 4;
fprintf('Area(S) = %.6f\n', AreaS);
fprintf('Area(D) = %.6f\n', AreaD);
disp('||r_x x r_y|| is the local area-scaling factor from D to S; since it is >1 (S is tilted/curved), Area(S) > Area(D).');

%% Problem 7
clear; clc;

R = 2;

disp('r_phi x r_theta = R^2*sin(phi)*(sin(phi)cos(theta),sin(phi)sin(theta),cos(phi)) = R*sin(phi)*r(phi,theta)');
disp('For 0<phi<pi, sin(phi)>0, so this is a positive multiple of r, which points outward.');
disp('h(phi,theta) = F(r).(r_phi x r_theta) = R^3*sin(phi)');

[Ps,Ts] = meshgrid(linspace(0,pi,41), linspace(0,2*pi,41));
Xsp = R*sin(Ps).*cos(Ts); Ysp = R*sin(Ps).*sin(Ts); Zsp = R*cos(Ps);

figure;
surf(Xsp,Ysp,Zsp); hold on;
phiA = linspace(0,pi,8); phiA = phiA(2:end-1);
thetaA = linspace(0,2*pi,13); thetaA = thetaA(1:end-1);
[Pc,Tc] = meshgrid(phiA,thetaA);
Xc2 = R*sin(Pc).*cos(Tc); Yc2 = R*sin(Pc).*sin(Tc); Zc2 = R*cos(Pc);
Un = sin(Pc).*cos(Tc); Vn = sin(Pc).*sin(Tc); Wn = cos(Pc);
quiver3(Xc2,Yc2,Zc2,0.6*Un,0.6*Vn,0.6*Wn,0);
axis equal; xlabel('x'); ylabel('y'); zlabel('z');
title('Sphere with outward unit normals');

Nvals = [10 20 40 80];
Flux = zeros(size(Nvals));
exactFlux = 4*pi*R^3;
for k = 1:length(Nvals)
    N = Nvals(k);
    dphi = pi/N; dtheta = 2*pi/N;
    phi = ((1:N)-0.5)*dphi;
    theta = ((1:N)-0.5)*dtheta;
    [Phi,Theta] = meshgrid(phi,theta);
    H = R^3*sin(Phi);
    Flux(k) = dphi*dtheta*sum(H(:));
end
errF = abs(Flux-exactFlux);
T = table(Nvals', Flux', errF', 'VariableNames', {'N','Flux_N','AbsError'})

fprintf('Exact flux = 4*pi*R^3 = %.6f\n', exactFlux);
disp('The error shrinks by about a factor of 4 each time N doubles (midpoint rule, 2nd order).');
disp('The area factor R^2*sin(phi) already sits inside h, so the midpoint sum needs no extra area weight;');
disp('r_phi x r_theta alone (not just the unit normal) supplies both the direction and this area factor.');