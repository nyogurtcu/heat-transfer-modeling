clear; clc; close all;
%% Parameters
L = 1;
N = 40;
dt = 1e-3;
t_end = 5;
a = 3;
%% Spatial grid
dx = 2*L/N;
x = -L:dx:L;
%% Initial temperature & Boundary Conditions
u_initial = 298 + 225*(1-(x/L).^2);
u_bc = 298;
%% Final results
u_bronze = u_initial;
u_powerlaw = u_initial;

%% Simulations
for j = 1:2
    u = u_initial;
    steps = round(t_end/dt);
    for n = 1:steps
        % Temperature-dependent diffusivity
        if j == 1
            % Bronze data
            k = interp1([298 373 473 523], ...
                        [4e-5 4.5e-5 5.2e-5 5.8e-5], ...
                        u,'linear','extrap');
        else
            % Cubic power-law model
            k = 0.005*(u/523).^a;
        end
        % Finite difference calculation
        u_new = u;
        for i = 2:N
            k_right = 0.5*(k(i)+k(i+1));
            k_left = 0.5*(k(i)+k(i-1));
            u_new(i) = u(i) + (dt/dx^2)* ...
                (k_right*(u(i+1)-u(i)) ...
                - k_left*(u(i)-u(i-1)));
        end
        % Boundary conditions
        u_new(1) = u_bc;
        u_new(end) = u_bc;
        u = u_new;
    end
    % Final temperature
    if j == 1
        u_bronze = u;
    else
        u_powerlaw = u;
    end
end

%% Plotting results
figure;
% Initial
plot(x,u_initial,'r--','LineWidth',2);
hold on;
% Final bronze values
plot(x,u_bronze,'b-','LineWidth',2);
% Final power-law values
plot(x,u_powerlaw,'b:','LineWidth',2.5);
grid on;
xlabel('Position, x');
ylabel('Temperature, u(x,t), K');
title('Comparison of Bronze and Extreme Variation Heat Transfer');
legend('Initial Temperature', ...
       'Final Bronze Temperature', ...
       'Final Extreme-Variation Temperature', ...
       'Location','best');
%% Save graph
exportgraphics(gcf,'Heat_Transfer_Comparison.png', ...
               'Resolution',300);
