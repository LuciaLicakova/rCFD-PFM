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

%% gas velocity 110

data = importdata('./I110_114BD/profiles.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(1);

plot(data(:,1), data(:,2),'r-','LineWidth',LW);

hold on;
grid on;

plot(data(:,1), data(:,3),'r--','LineWidth',LW);

plot(data(:,1), data(:,4),'k-','LineWidth',LW);
plot(data(:,1), data(:,5),'k--','LineWidth',LW);

data = importdata('./I110_114MS/profiles.out',' ',NHEADERLINES);

%plot(data(:,1), data(:,2),'m-','LineWidth',LW);
%plot(data(:,1), data(:,3),'m--','LineWidth',LW);

data = importdata('./I110_114BD_J/profiles.out',' ',NHEADERLINES);

plot(data(:,1), data(:,2),'b-','LineWidth',LW);
plot(data(:,1), data(:,3),'b--','LineWidth',LW);

xlabel('Vertical coordinate (m)','FontSize',FS);
ylabel('Fractional concentration (.)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
%axis([0 0.3 0.0 0.6]);

%% gas velocity 120

data = importdata('./I120_114BD/profiles.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(2);

plot(data(:,1), data(:,2),'r-','LineWidth',LW);

hold on;
grid on;

plot(data(:,1), data(:,3),'r--','LineWidth',LW);

plot(data(:,1), data(:,4),'k-','LineWidth',LW);
plot(data(:,1), data(:,5),'k--','LineWidth',LW);

data = importdata('./I120_114MS/profiles.out',' ',NHEADERLINES);

%plot(data(:,1), data(:,2),'m-','LineWidth',LW);
%plot(data(:,1), data(:,3),'m--','LineWidth',LW);

data = importdata('./I120_114BD_J/profiles.out',' ',NHEADERLINES);

plot(data(:,1), data(:,2),'b-','LineWidth',LW);
plot(data(:,1), data(:,3),'b--','LineWidth',LW);

xlabel('Vertical coordinate (m)','FontSize',FS);
ylabel('Fractional concentration (.)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
%axis([0 0.3 0.0 0.6]);

%% gas velocity 130

data = importdata('./I130_114BD/profiles.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(3);

plot(data(:,1), data(:,2),'r-','LineWidth',LW);

hold on;
grid on;

plot(data(:,1), data(:,3),'r--','LineWidth',LW);

plot(data(:,1), data(:,4),'k-','LineWidth',LW);
plot(data(:,1), data(:,5),'k--','LineWidth',LW);

data = importdata('./I130_114MS/profiles.out',' ',NHEADERLINES);

%plot(data(:,1), data(:,2),'m-','LineWidth',LW);
%plot(data(:,1), data(:,3),'m--','LineWidth',LW);

data = importdata('./I130_114BD_J/profiles.out',' ',NHEADERLINES);

plot(data(:,1), data(:,2),'b-','LineWidth',LW);
plot(data(:,1), data(:,3),'b--','LineWidth',LW);

xlabel('Vertical coordinate (m)','FontSize',FS);
ylabel('Fractional concentration (.)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
%axis([0 0.3 0.0 0.6]);

%% gas velocity 150

data = importdata('./I150_114BD/profiles.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(4);

plot(data(:,1), data(:,2),'r-','LineWidth',LW);

hold on;
grid on;

plot(data(:,1), data(:,3),'r--','LineWidth',LW);

plot(data(:,1), data(:,4),'k-','LineWidth',LW);
plot(data(:,1), data(:,5),'k--','LineWidth',LW);

data = importdata('./I150_114MS/profiles.out',' ',NHEADERLINES);

plot(data(:,1), data(:,2),'m-','LineWidth',LW);
plot(data(:,1), data(:,3),'m--','LineWidth',LW);

xlabel('Vertical coordinate (m)','FontSize',FS);
ylabel('Fractional concentration (.)','FontSize',FS);
%title('rCFD results (replay mode)','FontSize',FS);
%legend('bulk','d = 4 mm','d = 2 mm','Location','northeast','FontSize',FS);
%axis([0 0.3 0.0 0.6]);


