function [dadt] = nse_pg_demo(t,a,~,M,l,q)

c = [1; a]; % mean coefficient + modal coefficients
nModes = length(a);

rhs = zeros(nModes,1);

% Compute RHS = L*c + Q(c,c)
%M a_dot = RHS(a) 

for iMode = 1:nModes
    for jj = 1:(nModes+1)

        % nonlinear convection contribution
        for kk = 1:(nModes+1)
            rhs(iMode) = rhs(iMode) + q(iMode,jj,kk)*c(jj)*c(kk);
        end

        % diffusion contribution
        rhs(iMode) = rhs(iMode) + l(iMode,jj)*c(jj);
    end
end

% Petrov-Galerkin mass matrix correction
Mactive = M(1:nModes,1:nModes);

dadt = Mactive \ rhs;

end