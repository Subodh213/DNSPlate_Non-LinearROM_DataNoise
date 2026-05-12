%% Header
% Function to evolve Galerkin reduced-order system
% Modified for McKeon group tutorial 8/9/18
% 
% Modified from code by Mark Luchtenberg
% @see: Technical Report 01/2009 by DML, BRN and MS

function [dadt] = nse_gs_demo(t,a,~,l,q)

% Galerkin system For Navier-Stokes equations:
% da_idt = sum_{j=0}^N Lij*aj + sum_{j,k=0}^N q_ijk * a_j*a_k


c = [1; a]; % define: a_0 = 1
nModes = length(a);
dadt = zeros(nModes,1); % init

% Computed derivative
for iMode = 1:nModes
    for jj = 1:(nModes+1)
        for kk = 1:(nModes+1)
            dadt(iMode) = dadt(iMode) + q(iMode,jj,kk)*c(jj)*c(kk);
        end
        dadt(iMode) = dadt(iMode) + l(iMode,jj)*c(jj); %diffusion term
    end
end