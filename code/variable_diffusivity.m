clear; clc; close all;

%% 1. Parameters
L = 1;
N = 40;
dx = 2*L/N;
x = -L:dx:L;
dt = 1e-4;
t_end = 5;
a = 3;

%% Initial temperature (Celsius)
u_initial = 25 + 225*(1-(x/L).^2);
u_bc = 25;

%% Experimental Cu-10Sn bronze data (AF sample)
% T in Celsius
temp_data = [25 50 100 150 200 250];
% Approximate diffusivity readings
alpha_data = [14.4 15.2 16.7 18.1 19.3 20.55]*1e-6;

%% Power-law coefficient
C = 0.005;

%% Final results
u_bronze = u_initial;
u_powerlaw = u_initial;

%% Simulations
for j = 1:2
    u = u_initial;
    steps = round(t_end/dt);
    for n = 1:steps
        % Calculating diffusivity
        if j == 1
            % Experimental bronze data
            k = interp1(temp_data,alpha_data,...
                        u,'linear','extrap');
        else
            % Cubic power-law model
            k = C*((u+273.15)/523.15).^a;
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
        % Fixed boundary conditions
        u_new(1) = u_bc;
        u_new(end) = u_bc;
        u = u_new;
    end
    %final results
    if j == 1
        u_bronze = u;
    else
        u_powerlaw = u;
    end
end

%% Numerical results
centre = N/2+1;
fprintf('\n--- Simulation Results ---\n');
fprintf('Initial centre temperature: %.4f C\n',...
        u_initial(centre));
fprintf('Bronze centre temperature: %.4f C\n',...
        u_bronze(centre));
fprintf('Power-law centre temperature: %.4f C\n',...
        u_powerlaw(centre));
fprintf('Maximum difference: %.4f C\n',...
        max(abs(u_bronze-u_powerlaw)));

%% Graph 1: Bronze

figure('Color','w');
plot(x,u_initial,'g--','LineWidth',2.5);
hold on;
plot(x,u_bronze,'b-','LineWidth',2.5);
grid on;
box on;
xlabel('Position, x');
ylabel('Temperature, u(x,t) [°C]');
title('Heat Transfer in Cu-10Sn Bronze');
legend('Initial Temperature',...
    'Final Bronze Temperature',...
    'Location','best');
xlim([-L L]);
ylim([20 260]);
set(gca,'FontSize',11);
exportgraphics(gcf,'Bronze_Heat_Transfer.png',...
    'Resolution',300);

%% Graph 2: Extreme Power-Law Variation

figure('Color','w');
plot(x,u_initial,'g--','LineWidth',2.5);
hold on;
plot(x,u_powerlaw,'r-','LineWidth',2.5);
grid on;
box on;
xlabel('Position, x');
ylabel('Temperature, u(x,t) [°C]');
title('Heat Transfer: Extreme Power-Law Variation');
legend('Initial Temperature',...
    'Final Extreme Variation',...
    'Location','best');
xlim([-L L]);
ylim([20 260]);
set(gca,'FontSize',11);
exportgraphics(gcf,'PowerLaw_Heat_Transfer.png',...
    'Resolution',300);
disp('Simulation completed.');
