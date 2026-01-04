%% TVD RK 3rd order for 1D. Version v2026-01-03
% See Shu paper on TVD RK.
%{
                                                                    ,----,. 
                                   ,--.    ,----..                ,'   ,' | 
           .---.    ,---,.       ,--.'|   /   /   \             ,'   .'   | 
          /. ./|  ,'  .' |   ,--,:  : |  /   .     :          ,----.'    .' 
      .--'.  ' ;,---.'   |,`--.'`|  ' : .   /   ;.  \         |    |   .'   
     /__./ \ : ||   |   .'|   :  :  | |.   ;   /  ` ;         :    :  |--,  
 .--'.  '   \' .:   :  |-,:   |   \ | :;   |  ; \ ; |         :    |  ;.' \ 
/___/ \ |    ' ':   |  ;/||   : '  '; ||   :  | ; | '         |    |      | 
;   \  \;      :|   :   .''   ' ;.    ;.   |  ' ' ' :         `----'.'\   ; 
 \   ;  `      ||   |  |-,|   | | \   |'   ;  \; /  |           __  \  .  | 
  .   \    .\  ;'   :  ;/|'   : |  ; .' \   \  ',  /          /   /\/  /  : 
   \   \   ' \ ||   |    \|   | '`--'    ;   :    /          / ,,/  ',-   . 
    :   '  |--" |   :   .''   : |         \   \ .'           \ ''\       ;  
     \   \ ;    |   | ,'  ;   |.'          `---`              \   \    .'   
      '---"     `----'    '---'                                `--`-,-'     
        ,----,                                                              
      ,/   .`|                                         ,--.  .--,-``-.      
    ,`   .'  :              ,---,    ,-.----.      ,--/  /| /   /     '.    
  ;    ;     /     ,---.  .'  .' `\  \    /  \  ,---,': / '/ ../        ;   
.'___,/    ,'     /__./|,---.'     \ ;   :    \ :   : '/ / \ ``\  .`-    '  
|    :     | ,---.;  ; ||   |  .`\  ||   | .\ : |   '   ,   \___\/   \   :  
;    |.';  ;/___/ \  | |:   : |  '  |.   : |: | '   |  /         \   :   |  
`----'  |  |\   ;  \ ' ||   ' '  ;  :|   |  \ : |   ;  ;         /  /   /   
    '   :  ; \   \  \: |'   | ;  .  ||   : .  / :   '   \        \  \   \   
    |   |  '  ;   \  ' .|   | :  |  ';   | |  \ |   |    '   ___ /   :   |  
    '   :  |   \   \   ''   : | /  ; |   | ;\  \'   : |.  \ /   /\   /   :  
    ;   |.'     \   `  ;|   | '` ,/  :   ' | \.'|   | '_\.'/ ,,/  ',-    .  
    '---'        :   \ |;   :  .'    :   : :-'  '   : |    \ ''\        ;   
                  '---" |   ,.'      |   |.'    ;   |,'     \   \     .'    
                        '---'        `---'      '---'        `--`-,,-'      
                                                                           
%}
% NOTE: This requires the weno5_20260103 program. 
%inputs:
%    uu0 = current solution
%    f0 = flux
%    g0 = derivative of flux
%    dt = time steps

%% Load inputs

function output = weno_tvdrk3_20260103(uu0,f0,g0,dt0,dx0)
%%
un = uu0; % Current solution
f = f0; % flux
g = g0; % derivative of the flux function
dt = dt0;
dx = dx0;

leftboundary = un(1,1);
rightboundary = un(1,end);

Ln =@(fhatplus,fhatminus) (-1/dx)*(fhatplus - fhatminus); % This is the L(u^n);

%% First step
% Reconstruct
fhat = weno5_20260103(un,f,g);
fhatplus = fhat(2:end);
fhatminus = fhat(1:end-1);
% Solve
u1 = un + dt*Ln(fhatplus,fhatminus);

%% Second step
% Reconstruct
fhat = weno5_20260103(u1,f,g);
fhatplus = fhat(2:end);
fhatminus = fhat(1:end-1);
% Solve
u2 = (3/4).*un + (1/4).*u1 + (1/4).*dt.*Ln(fhatplus,fhatminus);

%% Third step
% Reconstruct
fhat = weno5_20260103(u2,f,g);
fhatplus = fhat(2:end);
fhatminus = fhat(1:end-1);
% Solve
un1 = (1/3).*un + (2/3)*u2 + (2/3).*dt.*Ln(fhatplus,fhatminus);

%% Output 
output = un1;
end