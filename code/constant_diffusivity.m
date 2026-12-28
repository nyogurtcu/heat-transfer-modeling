clear; clc; close all;

%% 1. Parameters 
L = 1;          % Domain goes from -L to L
k = 0.05;       % Thermal diffusivity
H = 100;        % Initial peak value
t_end = 1.0;    
N = 40;         
dt = 0.01;      
M = 5;          % Number of terms in analytical series 

%% 2. Grid Setup
dx = 2*L / N;
x = -L : dx : L;
r = k * dt / dx^2;
fprintf('Stability number r = %.3f (must be <= 0.5)\n', r);

%% 3. Numerical Solution 
u = H * (1 - (x/L).^2);   % Initial condition at t = 0
u(1) = 0; u(end) = 0;     

steps = round(t_end / dt);
for n = 1:steps
    u_new = u;
    for i = 2:N
        u_new(i) = u(i) + r * (u(i+1) - 2*u(i) + u(i-1));
    end
    u = u_new;
end

%% 4. Analytical Series Solution (M)
u_exact = zeros(size(x));
for m = 1:M
    odd = 2*m - 1;
    lambda = odd * pi / (2*L);
    A_m = (32*H / (odd^3 * pi^3)) * (-1)^(m+1);
    u_exact = u_exact + A_m * cos(lambda * x) * exp(-k * lambda^2 * t_end);
end

%% 5. Compare Results
figure(1);
plot(x, u, 'bo-', 'LineWidth', 1.8, 'MarkerSize', 4);
grid on;
xlabel('Position, x');
ylabel('Temperature, u(x,t)');
title(sprintf('Numerical Heat Equation Solution (N = %d)', N));

xlim([-L L]);

figure(2);
plot(x, u_exact, 'r-', 'LineWidth', 2);
grid on;
xlabel('Position, x');
ylabel('Temperature, u(x,t)');
title(sprintf('Analytical Heat Equation Solution (M = %d)', M));
xlim([-L L]);

error = abs(u_exact - u_new);
ErrorTable = table((1:length(x))', x', u', u_exact', error', ...
    'VariableNames', {'Step', 'Position', 'Numerical', ...
    'Analytical', 'Absolute_Error'});
disp(ErrorTable);

exportgraphics(figure(1), ... 
    'numerical_solution.png', 'Resolution', 300);

exportgraphics(figure(2), ... 
    'analytical_solution.png', 'Resolution', 300);
writetable(ErrorTable, 'absolute_error.csv');
