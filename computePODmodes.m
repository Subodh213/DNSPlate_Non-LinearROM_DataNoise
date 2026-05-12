% compute POD on static airfoil at 30 deg

clear all
close all

load DataStatic30.mat

%%
DataAll = [DataU;DataV];
DataMean = mean(DataAll,2);
%%
DataSub = DataAll-repmat(DataMean,1,nSnaps);

%% First, compute POD modes using the methodology from the Luchtenberg codes
dy = dx;
C = DataSub'*DataSub.*dx.*dy./nSnaps;
%%
[V,D] = eig(C);
[D,I] = sort(diag(D),'descend');
V = V(:,I);

%% Scale Fourier Coefficients: <a_i a_i> = lambda_i % a_i(t_j) = V(j,i)*sqrt(Nt*D(i))
nModes = 20;
PODCoef = zeros(nSnaps,nModes);
for i = 1:nModes
    for j = 1:nSnaps
        ModeFactor = sqrt(nSnaps*D(i));
        PODCoef(j,i) = V(j,i)*ModeFactor;
    end
end

%% Rearrange mean-subtracted velocity fields.
for ii = 1:nSnaps
    u(:,:,ii) = reshape(DataSub(1:end/2,ii),size(Ydat'))';
    v(:,:,ii) = reshape(DataSub(end/2+1:end,ii),size(Ydat'))';
end

%%
uMean = reshape(DataMean(1:end/2),size(Ydat'))';
vMean = reshape(DataMean(end/2+1:end),size(Ydat'))';


%% construct POD modes
% u_i = (1/sqrt(Nt*D(i))) * Sum_{j=1}^Nt u'(x,t_j)*V(j,i)
uPOD = zeros(ny,nx,nModes); vPOD = zeros(ny,nx,nModes); % init
for i = 1:nModes
    for j = 1:nSnaps
        uPOD(:,:,i) = uPOD(:,:,i) + V(j,i)*u(:,:,j);
        vPOD(:,:,i) = vPOD(:,:,i) + V(j,i)*v(:,:,j);
    end
    % Normalize
    modeFactor = 1 ./ sqrt(nSnaps*D(i));
    uPOD(:,:,i) = uPOD(:,:,i)*modeFactor;
    vPOD(:,:,i) = vPOD(:,:,i)*modeFactor;
end
%% check that they are orthonormal

Id = zeros(nModes,nModes);
for i=1:nModes
    for j = 1:nModes
        Id(i,j) = sum(sum(dx*dy.*( ...
            uPOD(:,:,i).*uPOD(:,:,j) + ...
            vPOD(:,:,i).*vPOD(:,:,j) )));
    end
end
%% next, compute POD modes instead with an SVD

% Need to weight by inner product weight matrices in space and time
weightSpace = dx.*dy;
weightTime = 1/nSnaps;
DataSubW = sqrt(weightSpace)*DataSub*sqrt(weightTime);

[U,S,V] = svd(DataSubW,'econ');
U = sqrt(weightSpace)\U;
V = sqrt(weightTime)\V;

for ii = 1:nModes
    uPODtest(:,:,ii) = reshape(U(1:end/2,ii),size(Ydat'))';
    vPODtest(:,:,ii) = reshape(U(end/2+1:end,ii),size(Ydat'))';
end
%%
figure
plot(D)
hold on
plot(diag(S).^2,'--')
legend('Method 1','Method 2 (SVD)')

%%
%D(1:10)./(diag(S(1:10,1:10)).^2)%2

%%
norm(uPODtest(:,:,1),'fro')
norm(uPOD(:,:,1),'fro')

%%
PODCoefTest = V*S;
figure
plot(PODCoef(:,1))
hold on
plot(PODCoefTest(:,1),'--')
xlabel('timestep')
%ylabel()
legend('Method 1','Method 2 (SVD)')
title('POD coefficients')
%%
load bodyCoordinatesPlate30.mat
figure
contourFactor = 1.2;
for ii = 1:6
    subplot(3,2,ii)
    makePlotNoLine(Xdat,Ydat,vPOD(:,:,ii),contourFactor)
    hold on
    plot(xBody,yBody,'k','Linewidth',2)
    ylim([-2.5,2.5])
    title(['POD mode ',num2str(ii),', $v$'])
end
%% Plot POD modes computed from SVD 
% These are not exactly the same, due to sign ambiguity
figure
contourFactor = 1.2;
for ii = 1:6
    subplot(3,2,ii)
    makePlotNoLine(Xdat,Ydat,vPODtest(:,:,ii),contourFactor)
    hold on
    plot(xBody,yBody,'k','Linewidth',2)
    ylim([-2.5,2.5])
    title(['POD mode ',num2str(ii),', $v$'])
end
%%
%norm 

%% Check that the modes agree with previously computed case

uPODnew = uPOD;
vPODnew = vPOD;
Cnew = C;

%load PODmodesPlate30_8modes.mat
%%
norm(Cnew-C)
norm(uPODnew(:,:,1:nModes) - uPOD,'fro')
norm(vPODnew(:,:,1:nModes) - vPOD,'fro')

%norm(uPODtest(:,:,1:nModes) - uPOD,'fro')
%norm(vPODtest(:,:,1:nModes) - vPOD,'fro')