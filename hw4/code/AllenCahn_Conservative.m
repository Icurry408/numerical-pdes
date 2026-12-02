clearvars
close all
clc

%% Problem 1: Basic Operator Splitting

% Spatial grid
N = 64;
h = 1/N;
epsilon = h;

% Cell-centered grid
x = h/2:h:1-h/2;           % Simplifies Laplacian operator for given Neumann BCs
y = x;
[X,Y] = meshgrid(x,y);

% Time discretization
T = 50;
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

%% Initial condition
rng(0);

U = epsilon*randn(N*N,1);
U = U - mean(U);           % since mean(U) is not identically zero
U0 = U;                    % Initial mass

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

end

% Maximum mass error print
massError = max(abs(mass - mass(1)));
fprintf('Maximum mass error = %.4e\n',massError);

%% Visualize phase separation

figure

sgtitle('Conservative Allen-Cahn: Phase Separation')
subplot(1,2,1)
imagesc(x,y,reshape(U0,N,N))
axis xy equal tight
clim([-1 1])
colorbar
title('Initial Mixed State')

subplot(1,2,2)
imagesc(x,y,reshape(U,N,N))
axis xy equal tight
clim([-1 1])
colorbar
title(sprintf('Phase Separation at t = %g',T))

%% Total mass over time

figure
plot(time,mass,'LineWidth',1.5)
xlabel('Time')
ylabel('Total Mass')
title('Mass Evolution: Conservative Allen-Cahn')
grid on

%% Problem 2: Conservation of Mass correction to Allen Cahn eqs
