function [l,q,M] = nseGalerkinCoeffsSSREV(X,Y,uMean,vMean,uTrialPOD,vTrialPOD,uTestPOD,vTestPOD,Re)

nModes = size(uTrialPOD,3);
nx = size(uMean,2);
ny = size(uMean,1);
dx = X(1,2)-X(1,1);
dy = Y(2,1)-Y(1,1);

q = zeros(nModes,nModes+1,nModes+1);
l = zeros(nModes,nModes+1);
M = zeros(nModes,nModes);

% Trial fields: mean + trial POD modes
uTrial = zeros(ny,nx,nModes+1);
vTrial = zeros(ny,nx,nModes+1);

uTrial(:,:,1) = uMean;
vTrial(:,:,1) = vMean;
uTrial(:,:,2:nModes+1) = uTrialPOD;
vTrial(:,:,2:nModes+1) = vTrialPOD;

% Test fields: only test modes, no mean 
uTest = uTestPOD;
vTest = vTestPOD;

% Mass matrix M_ij = <psi_i, phi_j>
for ii = 1:nModes
    for jj = 1:nModes
        M(ii,jj) = dx*dy*sum(sum( ...
            uTest(:,:,ii).*uTrialPOD(:,:,jj) + ...
            vTest(:,:,ii).*vTrialPOD(:,:,jj) ));
    end
end

% Convection tensor q_ijk = -<psi_i, (Phi_j · grad) Phi_k>
for ii = 1:nModes
    for jj = 1:nModes+1
        for kk = 1:nModes+1

            [dukdx, dukdy] = gradient(uTrial(:,:,kk),dx,dy);
            [dvkdx, dvkdy] = gradient(vTrial(:,:,kk),dx,dy);

            Cu = uTrial(:,:,jj).*dukdx + vTrial(:,:,jj).*dukdy;
            Cv = uTrial(:,:,jj).*dvkdx + vTrial(:,:,jj).*dvkdy;

            q(ii,jj,kk) = -dx*dy*sum(sum( ...
                Cu.*uTest(:,:,ii) + ...
                Cv.*vTest(:,:,ii) ));
        end
    end
end

% Diffusion matrix l_ij = <psi_i, (1/Re) Laplacian Phi_j>
for ii = 1:nModes
    for jj = 1:nModes+1
        dduj = 4*del2(uTrial(:,:,jj),dx,dy);
        ddvj = 4*del2(vTrial(:,:,jj),dx,dy);

        l(ii,jj) = 1/Re*dx*dy*sum(sum( ...
            dduj.*uTest(:,:,ii) + ...
            ddvj.*vTest(:,:,ii) ));
    end
end
end