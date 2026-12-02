clearvars
close all
clc

%% Problem 1: Basic Operator Splitting

% Spatial grid
N = 64;
h = 1/N;
epsilon = h;

% Cell-centered grid
x = h/2:h:1-h/2;                               % Simplifies Laplacian operator for given Neumann BCs
y = x;
[X,Y] = meshgrid(x,y);

% Time discretization
% T = 50;                                      % IC 1
T = 200;                                       % IC 2
dt_target = h;
nsteps = ceil(T/dt_target);
dt = T/nsteps;

fprintf('dt = %.6f, nsteps = %d\n',dt,nsteps);

%% Construct 2D Laplacian

e = ones(N,1);
D = spdiags([e -2*e e], -1:1, N, N)/h^2;

% Homogeneous Neumann boundary conditions
D(1,1) = -1/h^2;           % 1/h^2(phi_2 - phi_1) = phi_xx
D(N,N) = -1/h^2;

I = speye(N);
L = kron(I,D) + kron(D,I);

%% IC 1: Circular droplet
xc = 0.5;                                   % fix circular IC to center of grid
yc = 0.5;
R0 = 0.15;

r = sqrt((X-xc).^2 + (Y-yc).^2);

phi0 = tanh((R0-r)/(sqrt(2)*epsilon));      % maintain smooth phase transitions

U = phi0(:);
U0 = U;

%% IC 2: Two unequal droplets
% R1 = 0.10;
% R2 = 0.20;
% 
% r1 = sqrt((X-0.3).^2 + (Y-0.7).^2);
% r2 = sqrt((X-0.65).^2 + (Y-0.35).^2);
% 
% phi1 = tanh((R1-r1)/(sqrt(2)*epsilon));
% phi2 = tanh((R2-r2)/(sqrt(2)*epsilon));
% 
% phi0 = max(phi1,phi2);
% 
% U = phi0(:);
% U0 = U;

%% IC 3: Star-shaped droplet
% 
% xc = 0.5;
% yc = 0.5;
% 
% R0 = 0.23;
% a = 0.065;
% 
% r = sqrt((X-xc).^2 + (Y-yc).^2);
% theta = atan2(Y-yc,X-xc);
% 
% R = R0 + a*cos(5*theta);
% 
% phi0 = tanh((R-r)/(sqrt(2)*epsilon));
% 
% U = phi0(:);
% U0 = U;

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

% IC 1: Initialize radius
% radius = zeros(nsteps+1,1);
% radius(1) = sqrt(h^2*sum(U > 0)/pi);

%% IC 2: Initialize area
area = zeros(nsteps+1,1);
area(1) = h^2*sum(U > 0);

for n = 1:nsteps

    % Step 1: Diffusion
    Ustar = solver\U;

    % Step 2: Nonlinear reaction
    Ustarstar = phiODE(dt,Ustar);

    % Step 3: Mass correction
    sqrtF = 0.5*abs(Ustarstar.^2 - 1);
    beta = (sum(U0)-sum(Ustarstar))/(dt*sum(sqrtF));
    U = Ustarstar + dt*beta*sqrtF;

    % Record total mass
    mass(n+1) = h^2*sum(U);

    % IC 1: Record effective radius 
    radius(n+1) = sqrt(h^2*sum(U > 0)/pi);

    % IC 2: Record effective area of the positive phase
    area(n+1) = h^2*sum(U > 0);

end

% Maximum mass error print
massError = max(abs(mass - mass(1)));
fprintf('Maximum mass error = %.4e\n',massError);


%% Visualize phase separation

figure

sgtitle('Conservative Allen-Cahn: Single Droplet', 'FontSize',20,'FontWeight','bold')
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

%% Mass deviation over time

figure
plot(time,mass-mass(1),'LineWidth',1.5)
ylabel('Mass Deviation')
xlabel('Time')
title('Conservative Mass Evolution: Basic Allen-Cahn')
grid on

%% IC 1: Plot Radius evolution
figure
plot(time,radius,'LineWidth',1.5)
xlabel('Time')
ylabel('Effective Radius')
title('Droplet Radius Evolution')
grid on

%% IC 2: Print predicted final radius
% Rf_theory = sqrt(R1^2 + R2^2);
% Rf_num = sqrt(h^2*sum(U > 0)/pi);
% 
% fprintf('Predicted radius = %.6f\n',Rf_theory);
% fprintf('Numerical radius = %.6f\n',Rf_num);

%% IC 3: Print predict final radius

% Predicted final radius of conserved mass
Rf_theory = sqrt(R0^2 + a^2/2);
Rf_num = sqrt(h^2*sum(U > 0)/pi);

fprintf('Predicted radius = %.6f\n',Rf_theory);
fprintf('Numerical radius = %.6f\n',Rf_num);