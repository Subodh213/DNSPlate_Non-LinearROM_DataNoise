%% Header
% Function to generate L and Q tensors for Galerkin projection model
% Modified for McKeon group tutorial 8/9/18
% 
% Modified from code by Mark Luchtenberg
% @see: Technical Report 01/2009 by DML, BRN and MS

function [l,q] = nseGalerkinCoeffsSS(X,Y,uMean,vMean,uPOD,vPOD,uPOD2,vPOD2,Re)

% separate subspaces

% Compute convection term q_ijk
% q_ijk = - Int dxdy [ ( u_j*d/dx(u_k) + v_j*d/dy(u_k) )*u_i + ...
%                       ( u_j*d/dx(v_k) + v_j*d/dy(v_k) )*v_i ]
% Compute diffusion term
% l_ij = - Int dxdy [ (d^2/dx^2(u_j)+ d^2/dy^2(u_j) )*u_i + ...
%                        (d^2/dx^2(u_j)+ d^2/dy^2(u_j) )*u_i

nModes = size(uPOD,3);
nx = size(uMean,2);
ny = size(uMean,1);
dx = X(1,2)-X(1,1); % assume uniform grid
dy = Y(2,1)-Y(1,1);

% Initialize coefficient tensors
q = zeros(nModes,nModes+1,nModes+1);
l = zeros(nModes,nModes+1);

% Assemble mean and POD modes in one array
u = zeros(ny,nx,nModes+1);
v = zeros(ny,nx,nModes+1);
u(:,:,1) = uMean;
v(:,:,1) = vMean;
u(:,:,2:nModes+1) = uPOD; 
v(:,:,2:nModes+1) = vPOD;
u2(:,:,2:nModes+1) = uPOD2; 
v2(:,:,2:nModes+1) = vPOD2;

% Compute q_ijk
for ii = 1:nModes
    for jj = 1:nModes+1
        for kk = 1:nModes+1
            [dukdx, dukdy] = gradient(u(:,:,kk),dx,dy);
            [dvkdx, dvkdy] = gradient(v(:,:,kk),dx,dy);
            q(ii,jj,kk) = -dx*dy*sum(sum((...
                (u(:,:,jj).*dukdx + v(:,:,jj).*dukdy).*u(:,:,ii+1) + ...
                (u(:,:,jj).*dvkdx + v(:,:,jj).*dvkdy).*v(:,:,ii+1) )));
        end
    end
end

% Compute l_ij
for ii = 1:nModes
    for jj = 1:nModes+1
        dduj = 4*del2(u(:,:,jj),dx,dy);
        ddvj = 4*del2(v(:,:,jj),dx,dy);
        l(ii,jj) = 1/Re*dx*dy*sum(sum((dduj.*u2(:,:,ii+1) + ddvj.*v2(:,:,ii+1) )));
    end
end

        
