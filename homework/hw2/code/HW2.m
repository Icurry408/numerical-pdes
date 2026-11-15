%% HW2 - Force-Coupling Method for Poisson Problems
% Run this script from its folder with a sibling ../figures directory.
% Parts 1-3 execute normally. The optional animation is commented out.

clearvars
close all
clc

%% Part 1: Grid Convergence and Solver Comparison
Ns = [40 80 160];

errors = zeros(length(Ns),1);
hs = zeros(length(Ns),1);

IBdifferences = zeros(length(Ns),1);
errorNoIB = zeros(length(Ns),1);

 for k = 1:length(Ns)

    % Meshing
    N = Ns(k);
    h = (2*pi)/N;
    hs(k) = h;
    m = (N-1);
    x = linspace(0,2*pi,N+1);
    y = linspace(0,2*pi,N+1);

    [X,Y] = meshgrid(x,y);

    % Exact Solution
    u = sin(2*Y).*cos(2*X);
    lapExact = -8*sin(2*Y).*cos(2*X);
    
    % BVs of numerical solution
    uNum = zeros(N+1,N+1);
    uNum(1,:) = u(1,:);
    uNum(end,:) = u(end,:);
    uNum(:,1) = u(:,1);
    uNum(:,end) = u(:,end);

    %% Immersed Boundary Conditions 
    Nib = N;
    hib = (2*pi)/Nib;
    a = 1.2*h;

    % Interior Meshing
    Xib = X(2:N,2:N);
    Yib = Y(2:N,2:N);

    % Immersed boundary geometry
    theta = (0:Nib-1)*hib;
    xTheta = pi + cos(theta);
    yTheta = pi + sin(theta);
    uIB = (cos(2*xTheta).*sin(2*yTheta)).';

    % Handle to call applyIBSystem(...)
    Amult = @(z) applyIBSystem(z, m, h, Xib, Yib, xTheta, yTheta, a);
    
    %% RHS
    b = zeros(m^2,1);
        for j = 2:N
        for i = 2:N
            p = (i-1) + (j-2)*m;
            b(p) = h^2*lapExact(j,i);
            
            if i == 2
                b(p) = b(p) - u(j,1);
            end

            if i == N
                b(p) = b(p) - u(j,N+1);
            end

            if j == 2
                b(p) = b(p) - u(1,i);
            end

            if j == N
                b(p) = b(p) - u(N+1,i);
            end

        end
    end
    
    % Calculate interpolation of boundary conditions
    uBoundary = zeros(N+1,N+1);

    uBoundary(1,:) = u(1,:);
    uBoundary(end,:) = u(end,:);
    uBoundary(:,1) = u(:,1);
    uBoundary(:,end) = u(:,end);

    Jboundary = interpolateIB(uBoundary, X, Y, xTheta, yTheta, a, h);
    g = uIB(:) - Jboundary;
    
    % Create RHS vector
    RHS = [b; g];


%% Apply GMRes
tol = 1e-8;
[z, flag, relres, iter] = gmres(Amult, RHS, 1000, tol, 1);

uInterior = z(1:m^2);
q = z(m^2+1:end);

%% Reconstruct Solution
uNum = uBoundary;
uNum(2:N,2:N) = reshape(uInterior,m,m).';

% Calculate error for current resolution
errorInterior = u(2:N,2:N) - uNum(2:N,2:N);
errors(k) = norm(errorInterior(:),inf);

fprintf('N = %d, Error = %.6e, relres = %.3e\n', N, errors(k), relres);

% Solve original Poisson problem without IB forcing
AmultPoisson = @(v) applyLaplacian(v,m);

uNoIB = gmres(AmultPoisson, b, 1000, 1e-8, 1);
uNoIBGrid = reshape(uNoIB,m,m).';
errorGrid = u(2:N,2:N) - uNoIBGrid;
errorNoIB(k) = norm(errorGrid(:), inf);
IBdifferences(k) = norm(uInterior - uNoIB, inf);

%% Problem 1 vs. Problem 2: Solution Comparison
if N == 80

    % Reconstruct standard Poisson solution
    uPoisson = uBoundary;
    uPoisson(2:N,2:N) = reshape(uNoIB,m,m).';

    fig = figure('Color','w', 'Position',[100 100 1400 620]);

t = tiledlayout(1,2, 'TileSpacing','compact', 'Padding','compact');

% Standard Poisson solution
ax1 = nexttile;
surf(X,Y,uPoisson, 'FaceColor','interp', 'EdgeColor',[0.2 0.2 0.2], 'EdgeAlpha',0.15, 'LineWidth',0.3);
hold on;

title('(a) Standard Poisson','FontSize',14);
xlabel('$x$','Interpreter','latex');
ylabel('$y$','Interpreter','latex');
zlabel('$u(x,y)$','Interpreter','latex');

% Immersed-boundary solution
ax2 = nexttile;
surf(X,Y,uNum, 'FaceColor','interp', 'EdgeColor',[0.2 0.2 0.2], 'EdgeAlpha',0.15, 'LineWidth',0.3);
hold on;

% Draw the immersed boundary slightly above the surface
Ju = interpolateIB(uNum,X,Y,xTheta,yTheta,a,h);

plot3([xTheta xTheta(1)], [yTheta yTheta(1)], [Ju.' Ju(1)] + 0.04, 'k-','LineWidth',2.5);

title('(b) Immersed-Boundary Poisson','FontSize',14);
xlabel('$x$','Interpreter','latex');
ylabel('$y$','Interpreter','latex');
zlabel('$u(x,y)$','Interpreter','latex');

% Consistent formatting
for ax = [ax1 ax2]
    clim(ax,[-1 1]);
    zlim(ax,[-1.2 1.2]);
    xlim(ax,[0 2*pi]);
    ylim(ax,[0 2*pi]);
    view(ax,35,30);
    grid(ax,'on');
    ax.FontSize = 11;
end

% One shared colorbar
cb = colorbar(ax2);
cb.Layout.Tile = 'east';
cb.Label.String = 'u(x,y)';
cb.FontSize = 11;

exportgraphics(fig, fullfile('..','figures','poisson_IB_comparison.png'), 'Resolution',300);
end

end  % End of main loop

%% Convergence Orders

orders = NaN(length(Ns),1);

for k = 2:length(Ns)
    orders(k) = log(errors(k-1)/errors(k)) / log(hs(k-1)/hs(k));
end

Results = table(Ns', hs, errors, orders, 'VariableNames', {'N','h','Inf_Error','Order'});
disp(Results)

JuNum = interpolateIB(uNum, X, Y, xTheta, yTheta, a, h);
IBresidual = norm(JuNum - uIB, inf);

fprintf('IB constraint residual = %.6e\n', IBresidual);
fprintf('Maximum charge magnitude = %.6e\n', norm(q,inf));
fprintf('Difference due to IB = %.6e\n', IBdifferences(end));

IBResults = table(Ns', IBdifferences, 'VariableNames', {'N','IB_Difference'});
disp(IBResults)

Results = table(Ns', errors(:), errorNoIB, IBdifferences(:), 'VariableNames', {'N','IB_Error','Poisson_Error','IB_Difference'});
disp(Results)



%% Part 2: Immersed-Boundary Point Spacing
N = 80;
NibValues = [5 10 15 20 25 30 35 40 45 50 55 60];

nTests = length(NibValues);

errors = zeros(nTests,1);
IBdifferences = zeros(nTests,1);
errorNoIB = zeros(nTests,1);
IBresiduals = zeros(nTests,1);
maxCharges = zeros(nTests,1);
flags = zeros(nTests,1);
spacingTimes = zeros(nTests,1);

for k = 1:nTests

    % Meshing
    h = (2*pi)/N;
    hs(k) = h;
    m = (N-1);
    x = linspace(0,2*pi,N+1);
    y = linspace(0,2*pi,N+1);

    [X,Y] = meshgrid(x,y);

    % Exact Solution
    u = sin(2*Y).*cos(2*X);
    lapExact = -8*sin(2*Y).*cos(2*X);
    
    %% Immersed Boundary Conditions 
    Nib = NibValues(k);
    hib = (2*pi)/Nib;
    a = 1.2*h;

    % Interior Meshing
    Xib = X(2:N,2:N);
    Yib = Y(2:N,2:N);

    % Immersed boundary geometry
    theta = (0:Nib-1)*hib;
    xTheta = pi + cos(theta);
    yTheta = pi + sin(theta);
    uIB = (cos(2*xTheta).*sin(2*yTheta)).';

    % Handle to call applyIBSystem(...)
    Amult = @(z) applyIBSystem(z, m, h, Xib, Yib, xTheta, yTheta, a);
    
    % RHS
    b = zeros(m^2,1);
    for j = 2:N
        for i = 2:N
            p = (i-1) + (j-2)*m;
            b(p) = h^2*lapExact(j,i);
            
            if i == 2
                b(p) = b(p) - u(j,1);
            end

            if i == N
                b(p) = b(p) - u(j,N+1);
            end

            if j == 2
                b(p) = b(p) - u(1,i);
            end

            if j == N
                b(p) = b(p) - u(N+1,i);
            end

        end
    end
    
    % Calculate interpolation of boundary conditions
    uBoundary = zeros(N+1,N+1);

    uBoundary(1,:) = u(1,:);
    uBoundary(end,:) = u(end,:);
    uBoundary(:,1) = u(:,1);
    uBoundary(:,end) = u(:,end);

    Jboundary = interpolateIB(uBoundary, X, Y, xTheta, yTheta, a, h);
    g = uIB(:) - Jboundary;
    
    % Create RHS vector
    RHS = [b; g];


    %% Solve coupled immersed-boundary system
    tol = 1e-8;

    tic;
    [z,flag,relres,iter] = gmres(Amult,RHS,1000,tol,1);
    spacingTimes(k) = toc;

    flags(k) = flag;

    uInterior = z(1:m^2);
    q = z(m^2+1:end);

    %% Reconstruct solution and measure error
    uNum = uBoundary;
    uNum(2:N,2:N) = reshape(uInterior,m,m).';
    errorInterior = u(2:N,2:N) - uNum(2:N,2:N);
    errors(k) = norm(errorInterior(:),inf);

    % Solve original Poisson problem once, for comparison
    AmultPoisson = @(v) applyLaplacian(v,m);
    [uNoIB, poissonFlag] = gmres(AmultPoisson, b, 1000, tol, 1);
    uNoIBGrid = reshape(uNoIB,m,m).';
    errorGrid = u(2:N,2:N) - uNoIBGrid;
    errorNoIB(k) = norm(errorGrid(:),inf);
    IBdifferences(k) = norm(uInterior - uNoIB,inf);

    % Discrete IB constraint and charge diagnostics
    JuNum = interpolateIB(uNum, X, Y, xTheta, yTheta, a, h);
    IBresiduals(k) = norm(JuNum - uIB,inf);
    maxCharges(k) = norm(q,inf);

    fprintf('N = %d, Nib = %d, IB error = %.6e, relres = %.3e, flag = %d\n', N, Nib, errors(k), relres, flag);
    if flag ~= 0 || poissonFlag ~= 0
        warning('GMRES did not converge for at least one solve at N = %d',N);
    end

end  % End of main loop

%% IB Point Spacing Results

IBSpacing = 2*pi ./ NibValues(:);

SpacingResults = table(NibValues(:), IBSpacing, errors, IBresiduals, spacingTimes, flags, ...
    'VariableNames', {'Nib','IB_Spacing','IB_Error','IB_Residual','Time_s','GMRES_Flag'});
disp(SpacingResults);

figure('Color','w','Position',[100 100 1000 450]);

subplot(1,2,1);
plot(NibValues,errors,'o-','LineWidth',2,'MarkerSize',8);
xlabel('$N_{ib}$','Interpreter','latex','FontSize',15);
ylabel('Maximum Error','FontSize',15);
title('IB Spacing vs. Accuracy');
grid on;

subplot(1,2,2);
plot(NibValues,spacingTimes,'s-','LineWidth',2,'MarkerSize',8);
xlabel('$N_{ib}$','Interpreter','latex','FontSize',15);
ylabel('GMRES Time (s)','FontSize',15);
title('IB Spacing vs. Computational Cost');
grid on;

exportgraphics(gcf, fullfile('..','figures','problem2_spacing.png'), 'Resolution',300);

%% Problem 3: Almost Minimal Surface

N = 80;
h = 2*pi/N;
m = N-1;

x = linspace(0,2*pi,N+1);
y = linspace(0,2*pi,N+1);
[X,Y] = meshgrid(x,y);

% Immersed circle
Nib = N;
hib = 2*pi/Nib;
a = 1.2*h;

theta = (0:Nib-1)*hib;
xTheta = pi + cos(theta);
yTheta = pi + sin(theta);

uIB = (cos(2*xTheta).*sin(2*yTheta)).';

% Cartesian interior grid
Xib = X(2:N,2:N);
Yib = Y(2:N,2:N);

% Zero forcing and homogeneous outer boundary conditions
uBoundary = zeros(N+1,N+1);
b = zeros(m^2,1);
RHS = [b; uIB];

% Matrix-free GMRES solve
Amult = @(z) applyIBSystem(z,m,h,Xib,Yib,xTheta,yTheta,a);

[z,flag,relres] = gmres(Amult,RHS,1000,1e-8,1);

% Reconstruct solution
uInterior = z(1:m^2);
uNum = uBoundary;
uNum(2:N,2:N) = reshape(uInterior,m,m).';

% Check immersed-boundary constraint
Ju = interpolateIB(uNum,X,Y,xTheta,yTheta,a,h);
IBresidual = norm(Ju-uIB,inf);

fprintf('Problem 3: flag = %d, relres = %.3e, IB residual = %.3e\n', flag,relres,IBresidual);

%% Problem 3: Surface Plot

figure;
s = surf(X,Y,uNum, 'FaceColor','interp', 'EdgeColor',[0.2 0.2 0.2], 'EdgeAlpha',0.5, 'LineWidth',0.4);
hold on;

% Plot immersed boundary values
plot3(xTheta,yTheta,Ju.','k-', 'LineWidth',2);

% Show individual immersed boundary points
plot3(xTheta,yTheta,Ju.' + 0.075, 'k.', 'MarkerSize',22);

xlabel('x');
ylabel('y');
zlabel('u(x,y)');
title('Problem 3: Almost Minimal Surface');

colorbar;
view(35,35);
axis tight;
grid on;

exportgraphics(gcf, fullfile('..','figures','problem3_surface.pdf'),'Resolution',300);



%% Part 4: Rotating Immersed Boundary (optional; folded block)
% The MP4 is supplied in the Git repository. Remove %{...%} to regenerate it.
%
%{
% Rotating flower immersed-boundary animation

N = 80;
h = 2*pi/N;
m = N-1;
Nib = 80;
a = 1.2*h;

% Cartesian grid (fixed)
x = linspace(0,2*pi,N+1);
y = linspace(0,2*pi,N+1);
[X,Y] = meshgrid(x,y);

Xib = X(2:N,2:N);
Yib = Y(2:N,2:N);

% Flower geometry before rotation
theta = (0:Nib-1)*2*pi/Nib;
r = 1.4*(1 + 0.35*cos(3*theta));

x0 = r.*cos(theta);
y0 = r.*sin(theta);

% Fixed forcing and outer boundary conditions
b = zeros(m^2,1);

% Animation setup
nFrames = 80;
video = VideoWriter(fullfile('..','figures','rotating_flower.mp4'), 'MPEG-4');
video.FrameRate = 20;

open(video);
fig = figure('Color','w', 'Units','pixels', 'Position',[100 100 900 700], 'Resize','off');

for frame = 1:nFrames

    % 1. Calculate rotation angle
    phi = (2*pi/3)*(frame-1)/nFrames;

    % 2. Rotate the immersed boundary
    xTheta = pi + x0*cos(phi) - y0*sin(phi);
    yTheta = pi + x0*sin(phi) + y0*cos(phi);

    % 3. Calculate boundary values at new positions
    uIB = (cos(2*xTheta).*sin(2*yTheta)).';

    % 4. Build the system for this geometry
    RHS = [b;uIB];

    Amult = @(z) applyIBSystem( ...
        z,m,h,Xib,Yib,xTheta,yTheta,a);

    % 5. Solve
    [z,flag,relres,iter] = gmres(Amult,RHS,1000,1e-6,1);

    fprintf('Frame %d: flag=%d, relres=%.3e\n', frame,flag,relres);

    if flag ~= 0
    warning('GMRES failed at frame %d: relres = %.3e', frame,relres);
    continue;
end

    % 6. Reconstruct solution
    uNum = zeros(N+1,N+1);
    uNum(2:N,2:N) = reshape(z(1:m^2),m,m).';

    % 7. Plot surface and boundary
    clf;

    surf(X,Y,uNum, 'FaceColor','interp', 'EdgeColor',[0.2 0.2 0.2], 'EdgeAlpha',0.15, 'LineWidth',0.3);
    hold on;

    clim([-1 1]);

    cb = colorbar;
    cb.Label.String = 'u(x,y)';
    cb.Label.Interpreter = 'tex';
    cb.FontSize = 12;
    cb.Position = [0.88 0.15 0.025 0.7];

    Ju = interpolateIB(uNum,X,Y,xTheta,yTheta,a,h);
    IBresidual = norm(Ju-uIB,inf);

    fprintf('Frame %d: IB residual = %.3e\n', frame,IBresidual);

    plot3([xTheta xTheta(1)], [yTheta yTheta(1)], [Ju.' Ju(1)], 'k-','LineWidth',2);

    xlabel('$x$','Interpreter','latex');
    ylabel('$y$','Interpreter','latex');
    zlabel('$u(x,y)$','Interpreter','latex');

    title(sprintf('Rotating Flower: %.0f degrees', phi*180/pi));

    xlim([0 2*pi]);
    ylim([0 2*pi]);
    zlim([-1 1]);
    axis manual;

    view(35,35);
    axis manual;
    grid on;

    ax = gca;
    ax.Position = [0.10 0.12 0.72 0.78];

    % 8. Record frame
    drawnow;
    frameData = getframe(fig);
    writeVideo(video,frameData);

    fprintf('Frame %d/%d: flag=%d, relres=%.2e\n', frame,nFrames,flag,relres);
end

close(video);
%}

%% Local Functions

% Gaussian
function delta = deltaGaussian(dx, dy, a)
delta = exp(-(dx.^2 + dy.^2)/(2*a^2)) / (2*pi*a^2);
end

% Spread IB charges to Cartesian grid
function Sq = spreadIB(q, X, Y, xTheta, yTheta, a)

Sq = zeros(size(X));

for k = 1:length(q)

    dx = X - xTheta(k);
    dy = Y - yTheta(k);

    delta = deltaGaussian(dx, dy, a);

    Sq = Sq + q(k)*delta;

end
end

% Interpolate Cartesian solution to IB points
function Ju = interpolateIB(U, X, Y, xTheta, yTheta, a, h)

Nib = length(xTheta);
Ju = zeros(Nib,1);

for k = 1:Nib
    dx = X - xTheta(k);
    dy = Y - yTheta(k);

    delta = deltaGaussian(dx, dy, a);
    Ju(k) = h^2 * sum(U .* delta, 'all');
end

end

% Create function for the Laplacian on interior grid
function Lu = applyLaplacian(uVec, m)

% Reshape vector into interior grid
U = reshape(uVec, m, m).';

% Pad interior grid with zeros
Upad = zeros(m+2, m+2);
Upad(2:end-1, 2:end-1) = U;

% Apply five-point Laplacian
LuGrid = ...
    Upad(2:end-1, 3:end) + ...     % Right
    Upad(2:end-1, 1:end-2) + ...   % Left
    Upad(3:end, 2:end-1) + ...     % Up
    Upad(1:end-2, 2:end-1) - ...   % Down
    4*U;

% Convert grid back to column vector
Lu = reshape(LuGrid.', [], 1);

end

% Create function that performs the multiplication
function Az = applyIBSystem(z, m, h, X, Y, xTheta, yTheta, a)

u = z(1:m^2);
q = z(m^2+1:end);

% 5-pt Laplacian operator application
Lu = applyLaplacian(u,m);

% Spread charges
Sq = spreadIB(q, X, Y, xTheta, yTheta, a);
SqVec = reshape(Sq.', [], 1);

U = reshape(u, m, m).';

% Interpolate u to IB points
Ju = interpolateIB(U, X, Y, xTheta, yTheta, a, h);


Az = [Lu - h^2*SqVec; Ju];

end