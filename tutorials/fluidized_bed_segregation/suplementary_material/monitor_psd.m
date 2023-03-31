% 2022-08-17 
% Stefan Pirker
% Department of particulate flow modelling
% Linz, Austria

%% clear all

clear all;
close all;
clc;

%% post-proc param's

FS = 16;
MS = 10;
LW = 1;

NHEADERLINES = 0;

%% set reference psd

bulk_conc = zeros(5,1);

bulk_conc(1) = 0.1;
bulk_conc(2) = 0.15;
bulk_conc(3) = 0.445;
bulk_conc(4) = 0.205;
bulk_conc(5) = 0.1;

diam = zeros(5,1);

diam_23 = (2.0 * 0.001142);

diam(1) = 3./2. * diam_23;
diam(2) = 5./4. * diam_23;
diam(3) = diam_23;
diam(4) = 7./8. * diam_23;
diam(5) = 3./4. * diam_23;

%% bottom/top size distributions

figure(1);

data = importdata('./I110_114PD2/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(400:N_lines,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

v250 = sum(bottom_conc(1:5))

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

bottom_conc_ref = zeros(5,1);

for i=1:5
   
    bottom_conc_ref(i) = mean_data(i+10);
end

semilogx(diam(1:5)./diam(3), bottom_conc_ref(1:5),'k-','LineWidth',LW);

top_conc_ref = zeros(5,1);

for i=1:5
   
    top_conc_ref(i) = mean_data(i+15);
end

semilogx(diam(1:5)./diam(3), top_conc_ref(1:5),'k--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('v = 110','FontSize',FS);
legend('rCFD bottom','rCFD top','CFD-DEM bottom','CFD-DEM top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% bottom/top size distributions

figure(2);

data = importdata('./I120_114PD2/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(400:497,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

v250 = sum(bottom_conc(1:5))

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

bottom_conc_ref = zeros(5,1);

for i=1:5
   
    bottom_conc_ref(i) = mean_data(i+10);
end

semilogx(diam(1:5)./diam(3), bottom_conc_ref(1:5),'k-','LineWidth',LW);

top_conc_ref = zeros(5,1);

for i=1:5
   
    top_conc_ref(i) = mean_data(i+15);
end

semilogx(diam(1:5)./diam(3), top_conc_ref(1:5),'k--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('v = 120','FontSize',FS);
legend('rCFD bottom','rCFD top','CFD-DEM bottom','CFD-DEM top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);
%% bottom/top size distributions

figure(3);

data = importdata('./I130_114PD2/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(400:497,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

v250 = sum(bottom_conc(1:5))

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

bottom_conc_ref = zeros(5,1);

for i=1:5
   
    bottom_conc_ref(i) = mean_data(i+10);
end

semilogx(diam(1:5)./diam(3), bottom_conc_ref(1:5),'k-','LineWidth',LW);

top_conc_ref = zeros(5,1);

for i=1:5
   
    top_conc_ref(i) = mean_data(i+15);
end

semilogx(diam(1:5)./diam(3), top_conc_ref(1:5),'k--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('v = 130','FontSize',FS);
legend('rCFD bottom','rCFD top','CFD-DEM bottom','CFD-DEM top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);




%% long term simulation v = 110
figure(10);

data = importdata('./I110_114PD2_L/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

% first evaluation at 5 s
subplot(2,2,1);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(400:500,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 5s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% second evaluation at 10 s
subplot(2,2,2);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(900:1000,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 10s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% third evaluation at 15 s
subplot(2,2,3);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(1400:1500,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 15s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% fourth evaluation at 20 s
subplot(2,2,4);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(1900:2000,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 20s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);
%% long term simulation v = 120
figure(11);

data = importdata('./I120_114PD2_L/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

% first evaluation at 5 s
subplot(2,2,1);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(400:500,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 5s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% second evaluation at 10 s
subplot(2,2,2);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(900:1000,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 10s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% third evaluation at 15 s
subplot(2,2,3);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(1400:1500,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 15s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% fourth evaluation at 20 s
subplot(2,2,4);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(1900:2000,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 20s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% long term simulation v = 130
figure(12);

data = importdata('./I130_114PD2_L/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

% first evaluation at 5 s
subplot(2,2,1);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(400:500,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 5s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% second evaluation at 10 s
subplot(2,2,2);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(900:1000,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 10s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% third evaluation at 15 s
subplot(2,2,3);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(1400:1500,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 15s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% fourth evaluation at 20 s
subplot(2,2,4);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(1900:2000,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 20s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% set reference psd

bulk_conc = zeros(5,1);

bulk_conc(1) = 0.15;
bulk_conc(2) = 0.2;
bulk_conc(3) = 0.427;
bulk_conc(4) = 0.123;
bulk_conc(5) = 0.1;

diam = zeros(5,1);

diam_23 = (2.0 * 0.001142);

diam(1) = 2. * diam_23;
diam(2) = 3./2. * diam_23;
diam(3) = diam_23;
diam(4) = 3./4. * diam_23;
diam(5) = 1./2. * diam_23;

%% bottom/top size distributions

figure(6);

data = importdata('./I110_114PD4/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(400:N_lines,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

v250 = sum(bottom_conc(1:5))

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

bottom_conc_ref = zeros(5,1);

for i=1:5
   
    bottom_conc_ref(i) = mean_data(i+10);
end

semilogx(diam(1:5)./diam(3), bottom_conc_ref(1:5),'k-','LineWidth',LW);

top_conc_ref = zeros(5,1);

for i=1:5
   
    top_conc_ref(i) = mean_data(i+15);
end

semilogx(diam(1:5)./diam(3), top_conc_ref(1:5),'k--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('v = 110','FontSize',FS);
legend('rCFD bottom','rCFD top','CFD-DEM bottom','CFD-DEM top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% bottom/top size distributions

figure(7);

data = importdata('./I120_114PD4/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(400:N_lines,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

v250 = sum(bottom_conc(1:5))

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

bottom_conc_ref = zeros(5,1);

for i=1:5
   
    bottom_conc_ref(i) = mean_data(i+10);
end

semilogx(diam(1:5)./diam(3), bottom_conc_ref(1:5),'k-','LineWidth',LW);

top_conc_ref = zeros(5,1);

for i=1:5
   
    top_conc_ref(i) = mean_data(i+15);
end

semilogx(diam(1:5)./diam(3), top_conc_ref(1:5),'k--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('v = 120','FontSize',FS);
legend('rCFD bottom','rCFD top','CFD-DEM bottom','CFD-DEM top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% bottom/top size distributions

figure(8);

data = importdata('./I130_114PD4/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(400:N_lines,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

v250 = sum(bottom_conc(1:5))

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

bottom_conc_ref = zeros(5,1);

for i=1:5
   
    bottom_conc_ref(i) = mean_data(i+10);
end

semilogx(diam(1:5)./diam(3), bottom_conc_ref(1:5),'k-','LineWidth',LW);

top_conc_ref = zeros(5,1);

for i=1:5
   
    top_conc_ref(i) = mean_data(i+15);
end

semilogx(diam(1:5)./diam(3), top_conc_ref(1:5),'k--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('v = 130','FontSize',FS);
legend('rCFD bottom','rCFD top','CFD-DEM bottom','CFD-DEM top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% long term simulation v = 110
figure(16);

data = importdata('./I110_114PD4_L/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

% first evaluation at 5 s
subplot(2,2,1);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(400:500,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 5s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% second evaluation at 10 s
subplot(2,2,2);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(900:1000,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 10s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% third evaluation at 15 s
subplot(2,2,3);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(1400:1500,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 15s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% fourth evaluation at 20 s
subplot(2,2,4);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(1900:2000,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 20s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);
%% long term simulation v = 120
figure(17);

data = importdata('./I120_114PD4_L/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

% first evaluation at 5 s
subplot(2,2,1);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(400:500,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 5s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% second evaluation at 10 s
subplot(2,2,2);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(900:1000,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 10s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% third evaluation at 15 s
subplot(2,2,3);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(1400:1500,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 15s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% fourth evaluation at 20 s
subplot(2,2,4);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(1900:2000,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 20s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% long term simulation v = 130
figure(18);

data = importdata('./I130_114PD4_L/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

% first evaluation at 5 s
subplot(2,2,1);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(400:500,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 5s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% second evaluation at 10 s
subplot(2,2,2);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(900:1000,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 10s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% third evaluation at 15 s
subplot(2,2,3);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(1400:1500,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 15s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

% fourth evaluation at 20 s
subplot(2,2,4);

mean_data = zeros(20,1);

for i_data = 1:20
    
    mean_data(i_data) = mean(data(1900:2000,(i_data + 1)));
end

bottom_conc = zeros(5,1);

for i=1:5
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:5)./diam(3), bottom_conc(1:5),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(5,1);

for i=1:5
   
    top_conc(i) = mean_data(i+5);
end

semilogx(diam(1:5)./diam(3), top_conc(1:5),'r--','LineWidth',LW);

semilogx(diam(1:5)./diam(3), bulk_conc(1:5),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 20s','FontSize',FS);
legend('rCFD bottom','rCFD top','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);
