% This script constructs a nonlinear reduced-order model for flow past a 
% flat plate at 30 degree angle of attack, at Reynolds number 100, using 
% projection of the Navier-Stokes equations onto a subspace spanned by a 
% specified number of POD modes
% This version uses POD modes computed from noisy data
% here it is assumes that the mean is clean
clear all
close all

% to save space and time, POD modes have already been computed
load PODmodesPlate30s0p01.mat
uPODn = uPOD;
vPODn = vPOD;
Dn = D; % POD eigenvalues (square of singular values)
PODCoefn = PODCoef;
load PODmodesPlate30.mat % note this doesn't currently have clean D vector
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
for ii = 1:4
    subplot(4,1,ii)
    makePlotNoLine(Xdat,Ydat,vPOD(:,:,ii),contourFactor)
    hold on
    plot(xBody,yBody,'k','Linewidth',2)
    ylim([-2.5,2.5])
    title(['POD mode ',num2str(ii),', $v$'],'Interpreter','latex')
end
sgtitle('Modes from noisy data','Interpreter','latex')
%% check inner products

sum(sum(dx*dy*(uPOD(:,:,5).*uPOD(:,:,5) +vPOD(:,:,5).*vPOD(:,:,5)) ))
sum(sum(dx*dy*(uPOD(:,:,5).*uPOD(:,:,6) +vPOD(:,:,5).*vPOD(:,:,6)) ))


%% compute terms in Galerkin projection model
% this is now with noisy data
rModel = 4;
[l,q] = nseGalerkinCoeffsDemo(Xdat,Ydat,uMean,vMean,uPOD(:,:,1:rModel),vPOD(:,:,1:rModel),Re);
[ln,qn] = nseGalerkinCoeffsDemo(Xdat,Ydat,uMean,vMean,uPODn(:,:,1:rModel),vPODn(:,:,1:rModel),Re);

%% check size of noise
Idtest = zeros(nModes,nModes);
for i=1:nModes
    for j = 1:nModes
        Idtest(i,j) = sum(sum(dx^2.*( ...
            uPODn(:,:,i).*uPOD(:,:,j) + ...
            vPODn(:,:,i).*vPOD(:,:,j) )));
    end
end
diff = 1 - diag(Idtest);

%%
Diff =uPOD-uPODn;
%% Compare true and predicted variance of modes
figure
for ii = 1:20
    DiffVec = Diff(:,:,ii);
   varDiff(ii) =  var(DiffVec(:));
end
% note that how the original noise in the data scales to the modes depends
% on how things are normalized
Varpred = 1/nSnaps*(s^2./Dn(1:nModes));
figure
hold on
plot(varDiff)

plot(Varpred)

%% correct for ln

 Vars = s^2/nSnaps*diag(Dn(1:rModel).^-1);
% 4 is because we're taking derivatives in 2 directions
% 2*nx*ny is the snapshot size
lcorrection =4/Re*2*nx*ny*[zeros(rModel,1),Vars]%first column is for mean
lcorrectionDiag = 4/Re*2*nx*ny*diag(Vars)
lnc = ln +lcorrection
diff = l - ln
diffdiag = diag(l(:,2:end)-ln(:,2:end))
lcorrectionDiag./diffdiag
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
for ii = 1:4
    subplot(2,2,ii)
    plot(tData,PODCoef(:,ii),'linewidth',2)
    hold on
    plot(tPred,PODCoefPred(:,ii),'--','linewidth',2)
        plot(tPredn,PODCoefPredn(:,ii),'-.','linewidth',2)
        plot(tPrednc,PODCoefPrednc(:,ii),':','linewidth',2)
%ylim([-1.5,2.5])
xlim([0,tData(end)])
set(gca,'fontsize',16)
xlabel('$t$','interpreter','latex')
ylabel(['$a_',num2str(ii),'(t)$'],'interpreter','latex')
end
legend('True data','Predicted, clean modes','Predicted, noisy data','Predicted, noisy data with correction')
%% Attempt to do different subspaces

uPODa = uPOD;
vPODa = vPOD;

load PODmodesPlate30s0p01v2.mat
%load 
[lss,qss] = nseGalerkinCoeffsSS(Xdat,Ydat,uMean,vMean,uPODa,vPODa,uPOD,vPOD,Re);
%%
[tPredSS,PODCoefPredSS] = ode45('nse_gs_demo',[0 12.2],PODCoef(1,1:rModel),[],lss,qss);%,options);

%%  Attempt to do different subspaces Revised

[lssR,qssR,M] = nseGalerkinCoeffsSSREV(Xdat,Ydat,uMean,vMean,uPODa,vPODa,uPOD,vPOD,Re);

[tPredSSR,PODCoefPredSSR] = ode45('nse_pg_demo',[0 12.2],PODCoef(1,1:rModel),[],M,lssR,qssR);%,options);
%%
figure
for ii = 1:4
    subplot(5,1,ii+1)
    plot(tData,PODCoef(:,ii),'linewidth',2)
    hold on
    plot(tPred,PODCoefPred(:,ii),'--','linewidth',2)
        plot(tPredn,PODCoefPredn(:,ii),'-','linewidth',2)
        plot(tPrednc,PODCoefPrednc(:,ii),'-.','linewidth',2)
        plot(tPredSS,PODCoefPredSS(:,ii),':','linewidth',2)
        plot(tPredSSR,PODCoefPredSSR(:,ii),':','linewidth',2)
%ylim([-1.5,2.5])
xlim([0,tData(end)])
set(gca,'fontsize',14)
if ii > 3
xlabel('$t$','interpreter','latex')
end
set(gca,'TickLabelInterpreter','latex')

ylabel(['$a_',num2str(ii),'(t)$'],'interpreter','latex')

end
subplot(6,1,1)
hSub = subplot(511);
plot(1, nan,'linewidth',2)
hold on
plot(1, nan, '--','linewidth',2);
 plot(1, nan,'linewidth',2)
 plot(1, nan, '-.','linewidth',2);
  plot(1, nan, ':','linewidth',2);
  plot(1, nan, ':','linewidth',2);
set(hSub, 'Visible', 'off');
legend('True data','Predicted, clean data','Predicted, noisy data','Predicted, noisy data with correction','Predicted, noisy data with separate subspaces','Predicted, noisy data with separate subspaces Rev','interpreter','latex','location','southeast')
%ylim([-1.5,2])

legend boxoff
set(gcf,'position',[100 100 600 500])
%%
sum(sum(dx*dy*(uPODa(:,:,2).*uPOD(:,:,2) +vPODa(:,:,2).*vPOD(:,:,2)) ))
