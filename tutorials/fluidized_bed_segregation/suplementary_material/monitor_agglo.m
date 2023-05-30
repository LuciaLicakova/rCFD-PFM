% 2023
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

bulk_conc = zeros(6,1);

bulk_conc(1) = 0.0;
bulk_conc(2) = 0.1;
bulk_conc(3) = 0.15;
bulk_conc(4) = 0.445;
bulk_conc(5) = 0.205;
bulk_conc(6) = 0.1;

diam = zeros(6,1);

diam_23 = (2.0 * 0.001142);

diam(1) = 2. * diam_23;
diam(2) = 3./2. * diam_23;
diam(3) = 5./4. * diam_23;
diam(4) = diam_23;
diam(5) = 7./8. * diam_23;
diam(6) = 3./4. * diam_23;


%% long term simulation v = 120
figure(1);

data = importdata('./I120_114PD2_AGG0/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

%% first evaluation at 5 s
subplot(2,2,1);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(400:500,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'k-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'k--','LineWidth',LW);

data = importdata('./I120_114PD2_AGG/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

% first evaluation at 5 s
subplot(2,2,1);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(400:500,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'r-','LineWidth',LW);

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'r--','LineWidth',LW);

semilogx(diam(1:6)./diam(4), bulk_conc(1:6),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 5s','FontSize',FS);
legend('bottom - noAgg','top - noAgg','bottom - Agg','top - Agg','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% second evaluation at 10 s
subplot(2,2,2);

data = importdata('./I120_114PD2_AGG0/rCFD_monitor_poly.out',' ',NHEADERLINES);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(900:1000,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'k-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'k--','LineWidth',LW);

data = importdata('./I120_114PD2_AGG/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

% 2nd evaluation at 10 s
subplot(2,2,2);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(900:1000,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'r-','LineWidth',LW);

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'r--','LineWidth',LW);

semilogx(diam(1:6)./diam(4), bulk_conc(1:6),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 10s','FontSize',FS);
legend('bottom - noAgg','top - noAgg','bottom - Agg','top - Agg','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% third evaluation at 15 s
subplot(2,2,3);

data = importdata('./I120_114PD2_AGG0/rCFD_monitor_poly.out',' ',NHEADERLINES);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(1400:1500,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'k-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'k--','LineWidth',LW);

subplot(2,2,3);

data = importdata('./I120_114PD2_AGG/rCFD_monitor_poly.out',' ',NHEADERLINES);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(1400:1500,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'r--','LineWidth',LW);

semilogx(diam(1:6)./diam(4), bulk_conc(1:6),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 15s','FontSize',FS);
legend('bottom - noAgg','top - noAgg','bottom - Agg','top - Agg','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% fourth evaluation at 20 s
subplot(2,2,4);

data = importdata('./I120_114PD2_AGG0/rCFD_monitor_poly.out',' ',NHEADERLINES);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(1900:2000,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'k-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'k--','LineWidth',LW);

data = importdata('./I120_114PD2_AGG/rCFD_monitor_poly.out',' ',NHEADERLINES);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(1400:1500,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'r-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'r--','LineWidth',LW);

semilogx(diam(1:6)./diam(4), bulk_conc(1:6),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 20s','FontSize',FS);
legend('bottom - noAgg','top - noAgg','bottom - Agg','top - Agg','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% long term simulation v = 120
figure(2);

data = importdata('./I120_114PD2_AGG0/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

%% first evaluation at 5 s
subplot(2,2,1);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(400:500,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'k-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'k--','LineWidth',LW);

data = importdata('./I120_114PD2_AGG_C/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

% first evaluation at 5 s
subplot(2,2,1);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(400:500,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'b-','LineWidth',LW);

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'b--','LineWidth',LW);

semilogx(diam(1:6)./diam(4), bulk_conc(1:6),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 5s','FontSize',FS);
legend('bottom - noAgg','top - noAgg','bottom - AggCont','top - AggCont','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% second evaluation at 10 s
subplot(2,2,2);

data = importdata('./I120_114PD2_AGG0/rCFD_monitor_poly.out',' ',NHEADERLINES);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(900:1000,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'k-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'k--','LineWidth',LW);

data = importdata('./I120_114PD2_AGG_C/rCFD_monitor_poly.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

% 2nd evaluation at 10 s
subplot(2,2,2);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(900:1000,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'b-','LineWidth',LW);

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'b--','LineWidth',LW);

semilogx(diam(1:6)./diam(4), bulk_conc(1:6),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 10s','FontSize',FS);
legend('bottom - noAgg','top - noAgg','bottom - AggCont','top - AggCont','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% third evaluation at 15 s
subplot(2,2,3);

data = importdata('./I120_114PD2_AGG0/rCFD_monitor_poly.out',' ',NHEADERLINES);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(1400:1500,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'k-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'k--','LineWidth',LW);

subplot(2,2,3);

data = importdata('./I120_114PD2_AGG_C/rCFD_monitor_poly.out',' ',NHEADERLINES);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(1400:1500,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'b-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'b--','LineWidth',LW);

semilogx(diam(1:6)./diam(4), bulk_conc(1:6),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 15s','FontSize',FS);
legend('bottom - noAgg','top - noAgg','bottom - AggCont','top - AggCont','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

%% fourth evaluation at 20 s
subplot(2,2,4);

data = importdata('./I120_114PD2_AGG0/rCFD_monitor_poly.out',' ',NHEADERLINES);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(1900:2000,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'k-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'k--','LineWidth',LW);

data = importdata('./I120_114PD2_AGG_C/rCFD_monitor_poly.out',' ',NHEADERLINES);

mean_data = zeros((N_columns - 1),1);

for i_data = 1:(N_columns - 1)
    
    mean_data(i_data) = mean(data(1400:1500,(i_data + 1)));
end

bottom_conc = zeros(6,1);

for i=1:6
   
    bottom_conc(i) = mean_data(i);
end

semilogx(diam(1:6)./diam(4), bottom_conc(1:6),'b-','LineWidth',LW);

hold on;
grid on;

top_conc = zeros(6,1);

for i=1:6
   
    top_conc(i) = mean_data(i+6);
end

semilogx(diam(1:6)./diam(4), top_conc(1:6),'b--','LineWidth',LW);

semilogx(diam(1:6)./diam(4), bulk_conc(1:6),'k+','LineWidth',2*LW,'MarkerSize',10);

xlabel('Relative diameter (.)','FontSize',FS);
ylabel('Mass weight fraction (.)','FontSize',FS);
title('t = 20s','FontSize',FS);
legend('bottom - noAgg','top - noAgg','bottom - AggCont','top - AggCont','bulk material',...
    'Location','northeast');
axis([0.5 2 0.0 0.6]);

