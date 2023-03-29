% 2023 
% Stefan Pirker
% Department of particulate flow modelling
% Linz, Austria

%% clear all

clear all;
close all;
clc;

%% post-proc param's

FS = 20;
MS = 10;
LW = 1;

NHEADERLINES = 0;

%% replay - gas velocity 110

data = importdata('./I110_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)


figure(1);

subplot(2,1,1);

plot((data(:,1) - data(1,1)), data(:,2),'r-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'r--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'r:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean vertical coord (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

subplot(2,1,2);

%data = importdata('./bi25MS275/monitor_rCFD.out',' ',NHEADERLINES);


plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,6),'k--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,7),'k:','LineWidth',LW);

xlabel('Time (s)','FontSize',FS);
ylabel('Mean vertical coord (m)','FontSize',FS);
%title('bi-disperse CFD-DEM reference simulation','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

%% replay - gas velocity 120

data = importdata('./I120_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)


figure(2);

subplot(2,1,1);

plot((data(:,1) - data(1,1)), data(:,2),'r-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'r--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'r:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean vertical coord (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

subplot(2,1,2);

%data = importdata('./bi25MS275/monitor_rCFD.out',' ',NHEADERLINES);


plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,6),'k--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,7),'k:','LineWidth',LW);

xlabel('Time (s)','FontSize',FS);
ylabel('Mean vertical coord (m)','FontSize',FS);
%title('bi-disperse CFD-DEM reference simulation','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

%% replay - gas velocity 130

data = importdata('./I130_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)


figure(3);

subplot(2,1,1);

plot((data(:,1) - data(1,1)), data(:,2),'r-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'r--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'r:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean vertical coord (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

subplot(2,1,2);

%data = importdata('./bi25MS275/monitor_rCFD.out',' ',NHEADERLINES);


plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,6),'k--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,7),'k:','LineWidth',LW);

xlabel('Time (s)','FontSize',FS);
ylabel('Mean vertical coord (m)','FontSize',FS);
%title('bi-disperse CFD-DEM reference simulation','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);
%% replay, gas velocity 150

data = importdata('./I150_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(4);

subplot(2,1,1);

plot((data(:,1) - data(1,1)), data(:,2),'r-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'r--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'r:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean vertical coord (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

subplot(2,1,2);

%data = importdata('./bi25MS275/monitor_rCFD.out',' ',NHEADERLINES);


plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,6),'k--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,7),'k:','LineWidth',LW);

xlabel('Time (s)','FontSize',FS);
ylabel('Mean vertical coord (m)','FontSize',FS);
%title('bi-disperse CFD-DEM reference simulation','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

%% replay - gas velocity 110

data = importdata('./I110_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)


f = figure(10);

p = uipanel('Parent',f,'BorderType','none'); 
p.Title = 'Gas Velocity I110'; 
p.TitlePosition = 'centertop'; 
p.FontSize = FS;
p.FontWeight = 'bold';

subplot(4,1,1,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,6),'k--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,7),'k:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

subplot(4,1,2,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,2),'r-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'r--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'r:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

data = importdata('./I110_114MS/monitor_rCFD.out',' ',NHEADERLINES);

subplot(4,1,3,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,2),'m-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'m--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'m:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

data = importdata('./I110_114BD_J/monitor_rCFD.out',' ',NHEADERLINES);

subplot(4,1,4,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,2),'b-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'b--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'b:','LineWidth',LW);

xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('bi-disperse CFD-DEM reference simulation','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

%% replay - gas velocity 120

data = importdata('./I120_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)


f = figure(12);

p = uipanel('Parent',f,'BorderType','none'); 
p.Title = 'Gas Velocity I120'; 
p.TitlePosition = 'centertop'; 
p.FontSize = FS;
p.FontWeight = 'bold';

subplot(4,1,1,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,6),'k--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,7),'k:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

subplot(4,1,2,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,2),'r-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'r--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'r:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

data = importdata('./I120_114MS/monitor_rCFD.out',' ',NHEADERLINES);

subplot(4,1,3,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,2),'m-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'m--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'m:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

data = importdata('./I120_114BD_J/monitor_rCFD.out',' ',NHEADERLINES);

subplot(4,1,4,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,2),'b-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'b--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'b:','LineWidth',LW);
xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('bi-disperse CFD-DEM reference simulation','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

%% replay - gas velocity 130

data = importdata('./I130_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)


f = figure(13);

p = uipanel('Parent',f,'BorderType','none'); 
p.Title = 'Gas Velocity I130'; 
p.TitlePosition = 'centertop'; 
p.FontSize = FS;
p.FontWeight = 'bold';

subplot(4,1,1,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,6),'k--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,7),'k:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

subplot(4,1,2,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,2),'r-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'r--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'r:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

data = importdata('./I130_114MS/monitor_rCFD.out',' ',NHEADERLINES);

subplot(4,1,3,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,2),'m-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'m--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'m:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

data = importdata('./I130_114BD_J/monitor_rCFD.out',' ',NHEADERLINES);

subplot(4,1,4,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,2),'b-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'b--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'b:','LineWidth',LW);
xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('bi-disperse CFD-DEM reference simulation','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

%% replay - gas velocity 150

data = importdata('./I150_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)


f = figure(15);

p = uipanel('Parent',f,'BorderType','none'); 
p.Title = 'Gas Velocity I150'; 
p.TitlePosition = 'centertop'; 
p.FontSize = FS;
p.FontWeight = 'bold';

subplot(3,1,1,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,6),'k--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,7),'k:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

subplot(3,1,2,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,2),'r-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'r--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'r:','LineWidth',LW);

%xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

data = importdata('./I150_114MS/monitor_rCFD.out',' ',NHEADERLINES);

subplot(3,1,3,'Parent',p); 

plot((data(:,1) - data(1,1)), data(:,2),'m-','LineWidth',LW);

hold on;
grid on;

plot((data(:,1) - data(1,1)), data(:,3),'m--','LineWidth',LW);
plot((data(:,1) - data(1,1)), data(:,4),'m:','LineWidth',LW);

xlabel('Time (s)','FontSize',FS);
ylabel('Mean z (m)','FontSize',FS);
%title('bi-disperse CFD-DEM reference simulation','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);