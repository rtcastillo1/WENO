%% WENO5 - Version v20260102
%{
                                                           ,----,. 
                                   ,--.    ,----..       ,'   ,' | 
           .---.    ,---,.       ,--.'|   /   /   \    ,'   .'   | 
          /. ./|  ,'  .' |   ,--,:  : |  /   .     : ,----.'    .' 
      .--'.  ' ;,---.'   |,`--.'`|  ' : .   /   ;.  \|    |   .'   
     /__./ \ : ||   |   .'|   :  :  | |.   ;   /  ` ;:    :  |--,  
 .--'.  '   \' .:   :  |-,:   |   \ | :;   |  ; \ ; |:    |  ;.' \ 
/___/ \ |    ' ':   |  ;/||   : '  '; ||   :  | ; | '|    |      | 
;   \  \;      :|   :   .''   ' ;.    ;.   |  ' ' ' :`----'.'\   ; 
 \   ;  `      ||   |  |-,|   | | \   |'   ;  \; /  |  __  \  .  | 
  .   \    .\  ;'   :  ;/|'   : |  ; .' \   \  ',  / /   /\/  /  : 
   \   \   ' \ ||   |    \|   | '`--'    ;   :    / / ,,/  ',-   . 
    :   '  |--" |   :   .''   : |         \   \ .'  \ ''\       ;  
     \   \ ;    |   | ,'  ;   |.'          `---`     \   \    .'   
      '---"     `----'    '---'                       `--`-,-'     
     SHU's WEIGHTED ESSENTIALLY NON-OSCILLATORY 5TH ORDER SCHEME     
                  KUS Scientific Computing Laboratory

%}
% This version of WENO5 is streamlined with the parameters hard coded
% rather than computed as in previous version. 
%{ 

NOTES: 
inputdata   = cell averages
f1          = flux
g1          = derivative of the flux

%}

function output = weno5_20260103(inputdata,f1,g1)

uu1 = inputdata;
uu1 = uu1(:).'; % Force a row vector always.
xpoints = length(inputdata);

% Load flux.
f = f1;
g = g1;

k = 3; % number of points, also order of approximation

% For periodic BC, use these:
ghostleft = uu1(end-(k-1):end);
ghostright = uu1(1:k);

% Insert ghost points to uu1 to allow us to loop over all points and not
% drop a point.
uu1 = [ghostleft uu1 ghostright];
xpoints = size(uu1,2); % This is the total number of points including ghost points.

%% STEP 1 Split the flux using Lax Friedrich and reconstruct ==============
alpha_split = max(abs(g(uu1)));
fplus = (1/2).*(f(uu1) + alpha_split.*(uu1));
fminus = (1/2).*(f(uu1) - alpha_split.*(uu1));

%% STEP 2 Reconstruct
vplus = reconplus(fplus);
vminus = reconminus(fminus);

%% STEP 3 Output
reconstructed = vplus + vminus;

output = reconstructed;
end

%% FUNCTIONS ==============================================================

%% Reconstruction for positive flux
function output = reconplus(inputdata)
    % Setup preliminary parameters.
    k = 3; % Because this is WENO5.
    c1 = [1/3 -7/6 11/6]';
    c2 = [-1/6 5/6 1/3]';
    c3 = [1/3 5/6 -1/6]';
    coefstencil = [c1 c2 c3];
   
    v0 = inputdata; % To be updated later.
    xpoints = length(inputdata);
    stencilset = zeros(k,k,xpoints-2*(k)+1); % This is for checking of stencil.
    vstencil = zeros(k,k,xpoints-2*(k)+1); % We extract the function value corresponding to the stencil.
    for i = k:xpoints-(k)
        for r = 0:k-1
           stencilset(r+1,:,i-(k-1)) = i+r-2:i+r-2+k-1;
           vstencil(r+1,:,i-(k-1)) = v0(i+r-2:i+r-2+k-1);
        end
    end

    recon = zeros(k,xpoints-2*(k)+1);
    for j = 1:k
        for i = 1:xpoints-2*(k)+1
            recon(j,i) = vstencil(j,:,i)*coefstencil(:,j);
        end
    end
    
    betaplus = compute_beta(vstencil); % Compute beta
    omegaplus = compute_omega(betaplus); % Compute omega

    finalrecon = sum(recon.*omegaplus,1);

    % output.recon = recon; 
    % output.betaplus = betaplus;
    % output.omega = omegaplus;
    output = finalrecon;
end
%% Reconstruction for negative flux

function output = reconminus(inputdata)
    k = 3; % Because this is WENO5.
    c1 = [1/3 -7/6 11/6]';
    c2 = [-1/6 5/6 1/3]';
    c3 = [1/3 5/6 -1/6]';
    coefstencil = [c1 c2 c3];
    v0 = flip(inputdata,2); % To be updated later.
    xpoints = length(inputdata);
    stencilset = zeros(k,k,xpoints-2*(k)+1); % This is for checking of stencil.
    vstencil = zeros(k,k,xpoints-2*(k)+1); % We extract the function value corresponding to the stencil.
    for i = k:xpoints-(k)
        for r = 0:k-1
           stencilset(r+1,:,i-(k-1)) = i+r-2:i+r-2+k-1;
           vstencil(r+1,:,i-(k-1)) = v0(i+r-2:i+r-2+k-1);
        end
    end

    recon = zeros(k,xpoints-2*(k)+1);
    for j = 1:k
        for i = 1:xpoints-2*(k)+1
            recon(j,i) = vstencil(j,:,i)*coefstencil(:,j);
        end
    end
    
    betaminus = compute_beta(vstencil);
    omegaminus = compute_omega(betaminus); % Compute omega

    finalrecon = sum(recon.*omegaminus,1);

    % output.recon = flip(recon,2); 
    % output.betaminus = betaminus;
    % output.omega = omegaminus;
    output = flip(finalrecon,2);
end

%% Compute Betas
% vstencil is the stencil above.
function output = compute_beta(vstencil)
    k = 3;
    n = size(vstencil,3);
    beta = zeros(k,n);

    % Functions for beta
    betafunc0 =@(vv) (13/12)*(vv(1)-2*vv(2)+vv(3))^2 + ... 
        (1/4)*(3*vv(1) - 4*vv(2) + vv(3))^2;
    betafunc1 =@(vv) (13/12)*(vv(1)-2*vv(2)+vv(3))^2 + ...
        (1/4)*(vv(1) - vv(3))^2;
    betafunc2 =@(vv) (13/12)*(vv(1)-2*vv(2)+vv(3))^2 + ...
        (1/4)*(vv(1)-4*vv(2)+3*vv(3))^2;
    % We compute beta.
    for i = 1:n
            beta(:,i) = [betafunc0(vstencil(1,:,i));...
                         betafunc1(vstencil(2,:,i));...
                         betafunc2(vstencil(3,:,i))];
    end
    output = beta;
end

%% Compute omega
function output = compute_omega(beta)
    n = size(beta,2);
    k = size(beta,1);
    alpha = zeros(k,n);
    omega = zeros(k,n);

    epsilon = 10^(-6); % This is fixed. Alternatively, we can use the MATLAB built in eps.
    dr = [1/10 3/5 3/10]'; % pre-computed linear weights.
    
    alpha = dr./(epsilon + beta).^2; % For v_{i+1/2}
    alphasum = sum(alpha,1);
    omega = alpha./alphasum;
    output = omega;
end

