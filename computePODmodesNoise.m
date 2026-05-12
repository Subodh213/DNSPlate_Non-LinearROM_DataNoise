% compute POD on static airfoil at 30 deg

reload = 1;

if reload
    clear all
    close all
    load DataStatic30.mat
end
% dx = 0.04;
% dy = 0.04;
% clear x y
% [ny,nx] = size(Xdat);
%%
DataAll = [DataU;DataV];
DataMean = mean(DataAll,2);
%%
DataSub = DataAll-repmat(DataMean,1,nSnaps);

%% Add noise to DataSub for now
% to start with, do noise uncorrelated in space and time

s = 0.01;
DataSub = DataSub + s*randn(size(DataSub));

%%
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

%% Compute POD modes (changed to mean-subtracted data)
for ii = 1:nSnaps
    u(:,:,ii) = reshape(DataSub(1:end/2,ii),size(Ydat'))';
    v(:,:,ii) = reshape(DataSub(end/2+1:end,ii),size(Ydat'))';
end

%%
uMean = reshape(DataMean(1:end/2),size(Ydat'))';
vMean = reshape(DataMean(end/2+1:end),size(Ydat'))';


%%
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
%%

Id = zeros(nModes,nModes);
for i=1:nModes
    for j = 1:nModes
        Id(i,j) = sum(sum(dx^2.*( ...
            uPOD(:,:,i).*uPOD(:,:,j) + ...
            vPOD(:,:,i).*vPOD(:,:,j) )));
    end
end

%%

MM = 0.8;
%MM = 0.1;
vv = -1:0.1:1;
vvMean = vv;
vv(11)=[];
%vvMean(1)
vvMean(1) = -2;
figure
subplot(5,2,1)
[cv,ch] = contourf(Xdat,Ydat,vMean,vvMean*MM*2); shading flat
caxis([-MM MM]);
hold on
rectangle('position',[-0.5 -0.5 1 1],'curvature',[ 1 1],'facecolor','k')
ylim([-2 2])

title('Mean')
%hold on
%plot([0 1], [0 0],'k','LineWidth',1.2)
% plot(-1.08,0,'k.','MarkerSize',120)
cmap = redblue(20);
cmap(10:11,:)=1;
colormap(cmap)
axis equal
axis off

for ii = 1:9
    subplot(5,2,ii+1)
    [cv,ch] = contourf(Xdat,Ydat,vPOD(:,:,ii),vv*MM,'LineColor','none'); shading flat
    caxis([-MM MM]);
    hold on
    rectangle('position',[-0.5 -0.5 1 1],'curvature',[ 1 1],'facecolor','k')
    ylim([-2 2])
    title(['Mode ',num2str(ii)])
    
    %hold on
    %plot([0 1], [0 0],'k','LineWidth',1.2)
    % plot(-1.08,0,'k.','MarkerSize',120)
    cmap = redblue(20);
    cmap(10:11,:)=1;
    colormap(cmap)
    axis equal
    axis off
end
set(gcf,'position',[20 20 800 600])
