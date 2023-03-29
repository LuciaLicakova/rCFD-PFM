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

data = importdata('./I110_114MS/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(1);

plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

data = importdata('./I110_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

plot((data(:,1) - data(1,1)), data(:,5),'r-','LineWidth',LW);

title('I110','FontSize',FS);
xlabel('Time (s)','FontSize',FS);
ylabel('Mean vertical coord (m)','FontSize',FS);
%legend('MS','BD','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

%% replay - gas velocity 110

data = importdata('./I110_114MS/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(11);

plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

mean_value = mean(data(350:N_lines,5));

for i_line = 1:N_lines
    
    data(i_line, 2) = mean_value;
end

plot((data(:,1) - data(1,1)), data(:,2),'k--','LineWidth',LW);

data = importdata('./I110_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

plot((data(:,1) - data(1,1)), data(:,5),'r-','LineWidth',LW);

mean_value = mean(data(350:N_lines,5));

for i_line = 1:N_lines
    
    data(i_line, 2) = mean_value;
end

plot((data(:,1) - data(1,1)), data(:,2),'r--','LineWidth',LW);

title('I110','FontSize',FS);
xlabel('Time (s)','FontSize',FS);
ylabel('z coord (m)','FontSize',FS);
%legend('MS','BD','Location','northeast','FontSize',FS);
axis([3.5 5.0 0.05 0.1]);

%% replay - gas velocity 120

data = importdata('./I120_114MS/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(2);

plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

data = importdata('./I120_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

plot((data(:,1) - data(1,1)), data(:,5),'r-','LineWidth',LW);

title('I120','FontSize',FS);
xlabel('Time (s)','FontSize',FS);
ylabel('Mean vertical coord (m)','FontSize',FS);
%legend('MS','BD','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

%% replay - gas velocity 120

data = importdata('./I120_114MS/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(12);

plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

mean_value = mean(data(350:N_lines,5));

for i_line = 1:N_lines
    
    data(i_line, 2) = mean_value;
end

plot((data(:,1) - data(1,1)), data(:,2),'k--','LineWidth',LW);

data = importdata('./I120_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

plot((data(:,1) - data(1,1)), data(:,5),'r-','LineWidth',LW);

mean_value = mean(data(350:N_lines,5));

for i_line = 1:N_lines
    
    data(i_line, 2) = mean_value;
end

plot((data(:,1) - data(1,1)), data(:,2),'r--','LineWidth',LW);

title('I120','FontSize',FS);
xlabel('Time (s)','FontSize',FS);
ylabel('z coord (m)','FontSize',FS);
%legend('MS','BD','Location','northeast','FontSize',FS);
axis([3.5 5.0 0.05 0.1]);

%% replay - gas velocity 130

data = importdata('./I130_114MS/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(3);

plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

data = importdata('./I130_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

plot((data(:,1) - data(1,1)), data(:,5),'r-','LineWidth',LW);

title('I130','FontSize',FS);
xlabel('Time (s)','FontSize',FS);
ylabel('Mean vertical coord (m)','FontSize',FS);
%legend('MS','BD','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

%% replay - gas velocity 130

data = importdata('./I130_114MS/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(13);

plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

mean_value = mean(data(350:N_lines,5));

for i_line = 1:N_lines
    
    data(i_line, 2) = mean_value;
end

plot((data(:,1) - data(1,1)), data(:,2),'k--','LineWidth',LW);

data = importdata('./I130_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

plot((data(:,1) - data(1,1)), data(:,5),'r-','LineWidth',LW);

mean_value = mean(data(350:N_lines,5));

for i_line = 1:N_lines
    
    data(i_line, 2) = mean_value;
end

plot((data(:,1) - data(1,1)), data(:,2),'r--','LineWidth',LW);

title('I130','FontSize',FS);
xlabel('Time (s)','FontSize',FS);
ylabel('z coord (m)','FontSize',FS);
%legend('MS','BD','Location','northeast','FontSize',FS);
axis([3.5 5.0 0.05 0.1]);

%% replay - gas velocity 150

data = importdata('./I150_114MS/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(5);

plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

data = importdata('./I150_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

plot((data(:,1) - data(1,1)), data(:,5),'r-','LineWidth',LW);

title('I150','FontSize',FS);
xlabel('Time (s)','FontSize',FS);
ylabel('Mean vertical coord (m)','FontSize',FS);
%legend('MS','BD','Location','northeast','FontSize',FS);
axis([0 5.0 0.04 0.12]);

%% replay - gas velocity 150

data = importdata('./I150_114MS/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

figure(15);

plot((data(:,1) - data(1,1)), data(:,5),'k-','LineWidth',LW);

hold on;
grid on;

mean_value = mean(data(350:N_lines,5));

for i_line = 1:N_lines
    
    data(i_line, 2) = mean_value;
end

plot((data(:,1) - data(1,1)), data(:,2),'k--','LineWidth',LW);

data = importdata('./I150_114BD/monitor_rCFD.out',' ',NHEADERLINES);
        
[N_lines, N_columns] = size(data)

plot((data(:,1) - data(1,1)), data(:,5),'r-','LineWidth',LW);

mean_value = mean(data(350:N_lines,5));

for i_line = 1:N_lines
    
    data(i_line, 2) = mean_value;
end

plot((data(:,1) - data(1,1)), data(:,2),'r--','LineWidth',LW);

title('I150','FontSize',FS);
xlabel('Time (s)','FontSize',FS);
ylabel('z coord (m)','FontSize',FS);
%legend('MS','BD','Location','northeast','FontSize',FS);
axis([3.5 5.0 0.05 0.1]);

