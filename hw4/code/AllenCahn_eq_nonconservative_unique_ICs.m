clearvars
close all
clc

%% Charlie's rule: circular IC boundary for phase

% Spatial grid
N = 64;
h = 1/N;
epsilon = h;

% Cell-centered grid
x = h/2:h:1-h/2;                                % Simplifies Laplacian operator for given Neumann BCs
y = x;
[X,Y] = meshgrid(x,y);

% Time discretization
% T= 50;                                        % IC 1
T = 200;                                        % IC 2
dt_target = h;
nsteps = ceil(T/dt_target);
dt = T/nsteps;

fprintf('dt = %.6f, nsteps = %d\n',dt,nsteps);

%% Construct 2D Laplacian

e = ones(N,1);
D = spdiags([e -2*e e], -1:1, N, N)/h^2;

% Homogeneous Neumann boundary conditions
D(1,1) = -1/h^2;                                % 1/h^2(phi_2 - phi_1) = phi_xx
D(N,N) = -1/h^2;

I = speye(N);
L = kron(I,D) + kron(D,I);

%% Initial condition 1: Circular droplet
% xc = 0.5;                                     % fix circular IC to center of grid
% yc = 0.5;
% R0 = 0.15;
% 
% r = sqrt((X-xc).^2 + (Y-yc).^2);
% 
% phi0 = tanh((R0-r)/(sqrt(2)*epsilon));        % maintain smooth phase transitions
% 
% U = phi0(:);
% U0 = U;

%% Initial condition 2: Two unequal droplets

R1 = 0.10;
R2 = 0.20;

r1 = sqrt((X-0.3).^2 + (Y-0.7).^2);
r2 = sqrt((X-0.65).^2 + (Y-0.35).^2);

phi1 = tanh((R1-r1)/(sqrt(2)*epsilon));
phi2 = tanh((R2-r2)/(sqrt(2)*epsilon));

phi0 = max(phi1,phi2);

U = phi0(:);
U0 = U;

%% Operator splitting setup

% Backward Euler diffusion matrix
M = speye(N^2) - dt*epsilon^2*L;
solver = decomposition(M,'chol');

% Analytical nonlinear reaction solution
phiODE = @(t,phi0) phi0.*exp(t)./sqrt(1 + phi0.^2.*(exp(2*t)-1));

%% Solve Allen-Cahn equation

time = (0:nsteps)*dt;

mass = zeros(nsteps+1,1);
mass(1) = h^2*sum(U);

% IC 1: Initialize Radius
% radius = zeros(nsteps+1,1);                   
% radius(1) = sqrt(h^2*sum(U > 0)/pi);          

% IC 2: Initialize Area
area = zeros(nsteps+1,1);
area(1) = h^2*sum(U > 0);

% IC 3: 

for n = 1:nsteps

    % Step 1: Diffusion
    Ustar = solver\U;

    % Step 2: Nonlinear reaction
    U = phiODE(dt,Ustar);

    % Record total mass
    mass(n+1) = h^2*sum(U);

    % Record effective radius 
    % radius(n+1) = sqrt(h^2*sum(U > 0)/pi);

    % Record effective area of the positive phase
    area(n+1) = h^2*sum(U > 0);

end

%% Visualize phase separation

figure

sgtitle('Non-conservative Allen-Cahn Equation: Two Unequal Droplets', 'FontSize',20,'FontWeight','bold')
subplot(1,2,1)
imagesc(x,y,reshape(U0,N,N))
axis xy equal tight
clim([-1 1])
colorbar
title('Initial Condition')

subplot(1,2,2)
imagesc(x,y,reshape(U,N,N))
axis xy equal tight
clim([-1 1])
colorbar
title(sprintf('Solution at t = %g',T))

%% Total mass over time

figure
plot(time,mass,'LineWidth',1.5)
xlabel('Time')
ylabel('Total Mass')
title('Mass Evolution: Basic Allen-Cahn')
grid on

%% IC 1: Plot radius evolution
% R_exact = sqrt(max(R0^2 - 2*epsilon^2*time,0));
% 
% figure
% plot(time,radius,'b','LineWidth',1.5)
% hold on
% plot(time,R_exact,'r--','LineWidth',1.5)
% xlabel('Time')
% ylabel('Effective Radius')
% title('Droplet Radius Evolution')
% legend('Numerical','Curvature Approximation')
% grid on