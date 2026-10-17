%% MATLAB 1

clear; clc; close all;

% 6(a)
fprintf('m*(A) = m(A) = %.10f\n', pi);

% 6(b), (c), (d), (e)
x = zeros(1,1000);
N = zeros(1,1000);

for i = 1:1000
    epsilon = 1/i^3;

    R = 1 + 1/(sqrt(2)*i);
    k = -floor(i*R):floor(i*R);

    y = sqrt(max(0,(i*R)^2-k.^2));
    N(i) = sum(2*floor(y)+1);

    x(i) = N(i)*(1/i + 2*epsilon)^2;
end

figure;
plot(1:1000,x,'b','LineWidth',1.5);
hold on;
yline(pi,'r--','LineWidth',1.5);
xlabel('i');
ylabel('x_i');
legend('x_i','pi');
title('Approximation of Lebesgue Outer Measure');
grid on;

fprintf('x_1000 = %.10f\n',x(1000));
fprintf('pi = %.10f\n',pi);
fprintf('Error = %.10f\n',abs(x(1000)-pi));

%% MATLAB 2

clear; clc; close all;

% 7(a)
c = 2;
a = 1;
b = 4;

cA = scaleInterval(c,a,b);
disp('7(a): cA =');
disp(cA);

% 7(b)
cPlusA = shiftInterval(c,a,b);
disp('7(b): c + A =');
disp(cPlusA);

% 7(c)
n = 3;
C = cantorIntervals(n);

disp('7(c): Cantor intervals C_3 =');
disp(C);

% 7(d)
figure;
hold on;

for n = 1:8
    C = cantorIntervals(n);

    for j = 1:size(C,1)
        plot(C(j,:),[n n],'b','LineWidth',2);
    end
end

xlabel('x');
ylabel('n');
title('Cantor Set Construction');
yticks(1:8);
xlim([0 1]);
ylim([0.5 8.5]);
grid on;

% 7(e)
n = 1:20;
measure = (2/3).^n;

figure;
plot(n,measure,'o-','LineWidth',1.5);
xlabel('n');
ylabel('m(C_n)');
title('Measure of Cantor Set Approaches Zero');
grid on;

fprintf('m*(C) = 0\n');
fprintf('The Cantor set is closed, not open.\n');


function I = scaleInterval(c,a,b)
    I = sort([c*a,c*b]);
end

function I = shiftInterval(c,a,b)
    I = [c+a,c+b];
end

function C = cantorIntervals(n)
    C = [0 1];

    for i = 1:n
        a = C(:,1);
        b = C(:,2);
        d = (b-a)/3;

        C = [a a+d; b-d b];
        C = sortrows(C,1);
    end
end
