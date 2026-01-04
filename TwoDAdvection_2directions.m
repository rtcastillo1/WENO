%% 2d advection equation
% In this case, we consider an initial value that is just a vertical bar.
% We try 2 directions here.
clear
close all hidden
clc


%%  SETUP =====================================================
% Setup

xpoints = 50;
ypoints = 50;
tpoints = 300;

x = linspace(-1,1,xpoints);
y = linspace(-1,1,ypoints);
t = linspace(0,.1,tpoints);
dx = abs(x(2)-x(1));
dy = abs(y(2)-y(1));
%dt = t(2)-t(1);
%dt = 0.4 / (1/dx + 1/dy);
dt = 0.0082; % Fix this to allow longer time horizon
t = (0:tpoints-1)*dt;

mux = dt/dx;
muy = dt/dy;

u = setup(xpoints,ypoints,tpoints);
u_fd = setup(xpoints,ypoints,tpoints); % For the finite difference scheme
c1 = 1;
c2 = 2;

%% WENO-TVD ===============================================================
flux =@(u) u; % Flux for advection equation
fluxprime=@(u) 1; %derivative of flux for advection equation
f0 = flux;
g0 = fluxprime;

Ln =@(fhatxplus,fhatxminus,fhatyplus,fhatyminus)... 
    c1*(-1/dx)*(fhatxplus - fhatxminus) ... 
    - c2*(1/dy)*(fhatyplus - fhatyminus);

% f1 =@(u) (1/2).*u.^2; % Burgers' equation
% g1 =@(u) u;
% f0 = f1;
% g0 = g1;

tic
for n = 1:tpoints-1
    tempu0 = u(:,:,n); % Load previous solution

    % First step ---------------------------------------------
    for j = 1:ypoints
       ux(:,j) = weno5_20260103(tempu0(:,j),f0,g0);
    end
    uxp = ux(2:end,:);
    uxm = ux(1:end-1,:);

    for i = 1:xpoints
        uy(i,:) = weno5_20260103(tempu0(i,:),f0,g0);
    end
    uyp = uy(:,2:end);
    uym = uy(:,1:end-1); 

    u1 = tempu0 + dt*Ln(uxp,uxm,uyp,uym);
    
    % Second step -----------------------------------------
    for j = 1:ypoints
       ux(:,j) = weno5_20260103(u1(:,j),f0,g0);
    end
    uxp = ux(2:end,:);
    uxm = ux(1:end-1,:);

    for i = 1:xpoints
        uy(i,:) = weno5_20260103(u1(i,:),f0,g0);
    end
    uyp = uy(:,2:end);
    uym = uy(:,1:end-1);  

    u2 = (3/4).*tempu0 + (1/4).*u1 ...
        + (1/4).*dt.*Ln(uxp,uxm,uyp,uym);

    % Third step -----------------------------------------
    for j = 1:ypoints
       ux(:,j) = weno5_20260103(u2(:,j),f0,g0);
    end
    uxp = ux(2:end,:);
    uxm = ux(1:end-1,:);

    for i = 1:xpoints
        uy(i,:) = weno5_20260103(u2(i,:),f0,g0);
    end
    uyp = uy(:,2:end);
    uym = uy(:,1:end-1); 

    u(:,:,n+1) = (1/3).*tempu0 + (2/3)*u2 ...
        + (2/3).*dt.*Ln(uxp,uxm,uyp,uym);
    %}
end
toc


%% PLOT ===================================================================
filename = 'wenobartest_bidirectional.gif'
close all hidden
fig = figure(); % Create figure
% 1. INITIAL PLOT: Create the surface ONCE and save its handle 's'
s = surf(y, x, u(:,:,1), 'LineWidth', 0.5, 'FaceAlpha', 0.5); 
ax = gca; % Get the AXES handle

% 2. SET AXES PROPERTIES ONCE
xlabel(ax, 'x'); ylabel(ax, 'y'); zlabel(ax, 'u');
% Set Z limits manually to prevent the plot from shaking or autoscaling
zlim(ax, [-1 2]); 
grid(ax, 'on');
title('Solution using WENO5-TVDRK3')
% Set the desired view on the axes handle ONCE. This view will now be maintained.
view(ax, [20, 30]); 

drawnow
capture(filename, 1)

% 3. EFFICIENT ANIMATION LOOP
for t = 2:tpoints   
    % ONLY update the ZData property of the existing surface object 's'
    set(s, 'ZData', u(:,:,t)); 
    drawnow; % Forces MATLAB to update the display for the new data
    pause(.1)

    capture(filename,t)
end



%% SETUP INITIAL VALUE ====================================================

function output = setup(xpoints0,ypoints0,tpoints0)
xpoints = xpoints0;
ypoints = ypoints0;
tpoints = tpoints0;

%
x = linspace(-1,1,xpoints);
y = linspace(-1,1,ypoints);
t = linspace(0,1,tpoints);
dx = x(2)-x(1);
dy = y(2)-y(1);
dt = t(2)-t(1);
mux = dt/dx;
muy = dt/dy;
%}
%t = linspace(0,.1,tpoints);
dx = abs(x(2)-x(1));
dy = abs(y(2)-y(1));
%dt = t(2)-t(1);
dt = 0.01 / (1/dx + 1/dy);
t = (0:tpoints-1)*dt;


c = 1;  % Roe speed

% Initialize the solution matrix
u = zeros(xpoints, ypoints, tpoints);
[X,Y] = meshgrid(x,y);

u(10:20,10:20,1) = 1;
u(7:9,7:9,1) = -1;

%% Alternative initial value
%{
% Initial condition parameters for the Gaussian pulse
amplitude = 1.0;
x_center = 0.0;
y_center = 0.0;
sigma = 0.2; % Standard deviation (controls width)

% Initialize the solution matrix
u = zeros(xpoints, ypoints, tpoints);
[X,Y] = meshgrid(x,y);

% Apply the 2D Gaussian function to the first time step (t=1)
% u(:,:,1) = amplitude * exp( -((X - x_center).^2 + (Y - y_center).^2) / (2*sigma^2) );

% Gaussian initial value (bar)
init = exp(-(x).^2/(2*0.1^2));
u(:,:,1) = repmat(init,[xpoints 1]);
%}

output = u;
end

%% Capture plot and save as gif ===========================================
% Capture frame and save as gif. k is the index of frames (time index). 
function capture(filename,k)
    frame = getframe(gcf);
    img = frame2im(frame);
    [imind, cm] = rgb2ind(img, 256);

    % Write to GIF
    if k == 1
        imwrite(imind, cm, filename, 'gif', ...
                'Loopcount', inf, 'DelayTime', 0.05);
    else
        imwrite(imind, cm, filename, 'gif', ...
                'WriteMode', 'append', 'DelayTime', 0.05);
    end
end
