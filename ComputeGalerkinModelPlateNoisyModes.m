% This script constructs a nonlinear reduced-order model for flow past a 
% flat plate at 30 degree angle of attack, at Reynolds number 100, using 
% projection of the Navier-Stokes equations onto a subspace spanned by a 
% specified number of POD modes

% Here noise is added directly to the modes 

clear all
close all

% to save space and time, POD modes have already been computed
load PODmodesPlate30.mat
Re = 100;
load bodyCoordinatesPlate30.mat
%% Plot POD modes           
figure

subplot(2,1,1)
contourFactor = 1;
makePlotNoLine(Xdat,Ydat,uMean-1,contourFactor)
hold on
plot(xBody,yBody,'k','Linewidth',2)
title('Mean streawise velocity, $u_M$', 'interpreter','latex')
ylim([-2,2.5])
subplot(2,1,2)
makePlotNoLine(Xdat,Ydat,vMean,contourFactor)
hold on
plot(xBody,yBody,'k','Linewidth',2)
title('Mean transverse velocity, $v_M$', 'interpreter','latex')
ylim([-2,2.5])

%%
figure
contourFactor = 1.2;
for ii = 1:6
    subplot(3,2,ii)
    makePlotNoLine(Xdat,Ydat,vPOD(:,:,ii),contourFactor)
    hold on
    plot(xBody,yBody,'k','Linewidth',2)
    ylim([-2.5,2.5])
    title(['POD mode ',num2str(ii),', $v$'],'Interpreter','latex')
end
sgtitle('Clean modes','Interpreter','latex')
%% compute terms in Galerkin projection model
rModel = 6;
[l,q] = nseGalerkinCoeffsDemo(Xdat,Ydat,uMean,vMean,uPOD(:,:,1:rModel),vPOD(:,:,1:rModel),Re);
%% Now add noise to modes directly

s = 0.004;

un = s*randn(size(uPOD));
vn = s*randn(size(vPOD));
%% check size of noise

sum(sum(dx*dy*(un(:,:,5).*un(:,:,5) +vn(:,:,5).*vn(:,:,5)) ));%*dx*dy


Idn = zeros(nModes,nModes);
for i=1:nModes
    for j = 1:nModes
        Idn(i,j) = sum(sum(dx^2.*( ...
            un(:,:,i).*un(:,:,j) + ...
            vn(:,:,i).*vn(:,:,j) )));
    end
end
mean(diag(Idn))
2*s^2*dx*dy*nx*ny % good

%%
uPODn = uPOD + s*randn(size(uPOD));
vPODn = vPOD + s*randn(size(vPOD));

%%

figure
contourFactor = 1.2;
for ii = 1:6
    subplot(3,2,ii)
    makePlotNoLine(Xdat,Ydat,vPODn(:,:,ii),contourFactor)
    hold on
    plot(xBody,yBody,'k','Linewidth',2)
    ylim([-2.5,2.5])
    title(['POD mode ',num2str(ii),', $v$'],'Interpreter','latex')
end
sgtitle('Noisy modes','Interpreter','latex')
%%
[ln,qn] = nseGalerkinCoeffsDemo(Xdat,Ydat,uMean,vMean,uPODn(:,:,1:rModel),vPODn(:,:,1:rModel),Re);
%% correct for ln
%dt = tData(2)-tData(1);

 Corrfact = 1*dx^2;
 Vars = s^2*eye(rModel);
 % 4 is because we're taking derivatives in 2 directions
 % 2*nx*ny is the snapshot size
lcorrection =4/Re*2*nx*ny*[zeros(rModel,1),Vars]%first column is for mean
lnc = ln +lcorrection

diff = ln - l
%%  Predict system evolution
% use clean data for initial condition here

[tPred,PODCoefPred] = ode45('nse_gs_demo',[0 12.2],PODCoef(1,1:rModel),[],l,q);%,options);
[tPredn,PODCoefPredn] = ode45('nse_gs_demo',[0 12.2],PODCoef(1,1:rModel),[],ln,qn);%,options);
[tPrednc,PODCoefPrednc] = ode45('nse_gs_demo',[0 12.2],PODCoef(1,1:rModel),[],lnc,qn);%,options);


%%
tData = 0:0.2:12.2;
%set(groot,'defaulttextinterpreter','latex');  
%set(groot, 'defaultAxesTickLabelInterpreter','latex');  
%set(groot, 'defaultLegendInterpreter','latex');
figure
for ii = 1:2
    subplot(1,2,ii)
    plot(tData,PODCoef(:,ii),'linewidth',2)
    hold on
    plot(tPred,PODCoefPred(:,ii),'--','linewidth',2)
        plot(tPredn,PODCoefPredn(:,ii),'-.','linewidth',2)
        plot(tPrednc,PODCoefPrednc(:,ii),':','linewidth',2)
ylim([-1.5,2.5])
xlim([0,tData(end)])
set(gca,'fontsize',16)
xlabel('$t$','interpreter','latex')
ylabel(['$a_',num2str(ii),'(t)$'],'interpreter','latex')
end
legend('True data','Predicted, clean modes','Predicted, noisy modes','Predicted, noisy modes with correction' )

