% 2025 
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

%%  Load data from exp

fid = fopen('../data/plant_probes/sensors_hot_top_3.csv', 'r');
exp_top = textscan(fid, '%s %f %f %f %f %f %f %f %f %f %f %s %f %f','Delimiter',',', 'Headerlines', 1)
[n_exp_top, n_tmp] = size(exp_top{2})
fclose(fid);

fid = fopen('../data/plant_probes/sensors_hot_bot_1.csv', 'r');
exp_bot = textscan(fid, '%s %f %f %f %f %f %f %f %f %f %f %s %f %f','Delimiter',',', 'Headerlines', 1)
[n_exp_bot, n_tmp] = size(exp_bot{2})
fclose(fid);


%%

%CFD_top = importdata('./CFD_vs_EXP/CFD_top/frame_id_values.out',' ');
CFD_top = importdata('./CFD_vs_EXP/CFD_top_3/CFD_temperature_probes.out',' ');
%CFD_bot = importdata('./CFD_vs_EXP/CFD_bottom/frame_id_values.out',' ');
CFD_bot = importdata('./CFD_vs_EXP/CFD_bot_1/CFD_temperature_probes.out',' ');

[n_CFD, n_tmp] = size(CFD_top)
[n_CFD, n_tmp] = size(CFD_bot)

%CFD_top_MinMax = importdata('./CFD_vs_EXP/CFD_top/minMaxTemp_monitor.out',' ');
CFD_top_MinMax = importdata('./CFD_vs_EXP/CFD_top_3/CFD_minMaxTemp_monitor.out',' ');
%CFD_bot_MinMax = importdata('./CFD_vs_EXP/CFD_bottom/minMaxTemp_monitor.out',' ');
CFD_bot_MinMax = importdata('./CFD_vs_EXP/CFD_bot_1/CFD_minMaxTemp_monitor.out',' ');

[n_minmax, n_tmp] = size(CFD_top_MinMax)

rCFD_top = importdata('./CFD_vs_EXP/rCFD_top_3_Diff1p0/rCFD_temperature_probes.out',' ');
%rCFD_top = importdata('../temperature_probes.out',' ');
%rCFD_bot = importdata('./CFD_vs_EXP/rCFD_bottom/temperature_probes.out',' ');
rCFD_bot = importdata('./CFD_vs_EXP/rCFD_bot_1_Diff1p0/rCFD_temperature_probes.out',' ');

[n_rCFD, n_tmp] = size(rCFD_top)
%% CSTR

figure(1);

% 1st subplot (bot)
% =================
subplot(2,2,1);

dm = 0.01 % 10 ml/s
M = 0.095*0.095*3.14*0.225*1000
cp = 4182
T_ref = 273
T0_bot = (exp_bot{2}(1)+exp_bot{11}(1))/2 + 273
%T0_bot = 290
H_r_0 = cp * (T0_bot-T_ref) * M

T_mean = zeros(n_exp_bot,1);
T_hetero = zeros(n_exp_bot,1);

T_mean(1) = T0_bot;

H_r = H_r_0;

for i_line = 2:n_exp_bot
   
    H_r = H_r + dm*cp*(exp_bot{2}(i_line)+exp_bot{11}(i_line) - 2*(T_mean(i_line-1)-T_ref));
    
    T_mean(i_line) = H_r / (cp * M) + T_ref;
end

plot((1:n_exp_bot), T_mean, 'b-','LineWidth', 2*LW)
grid on;
hold on;

axis([0 750 285 305 ]);
title('T Out','FontSize',1.2*FS,'Color','black','FontWeight','bold');
ylabel('Temp (K)','Color','black','FontSize',FS);
%xlabel('Time (s)','FontSize',FS);
legend({'CSTR'},'FontSize',16, 'Location','northeast');
ax = gca;
ax.FontSize = 14;
ax.YLabel.FontSize = 20;
ax.XLabel.FontSize = 20;
ax.Title.FontSize = 20;

% 3rd subplot
% ===========
subplot(2,2,3);

plot((1:n_exp_bot),T_hetero , 'b-','LineWidth', 2*LW)
grid on;
hold on;

axis([0 750 0 55 ]);
title('T Hetero','FontSize',1.2*FS,'Color','black','FontWeight','bold');
ylabel('\Delta Temp (K)','Color','black','FontSize',FS);
xlabel('Time (s)','FontSize',FS);
%legend({'CSTR'},'FontSize',FS, 'Location','northeast');
ax = gca;
ax.FontSize = 14;
ax.YLabel.FontSize = 20;
ax.XLabel.FontSize = 20;
ax.Title.FontSize = 20;

% 2nd subplot (top)
% =================
subplot(2,2,2);

dm = 0.01 % 10 ml/s
M = 0.095*0.095*3.14*0.225*1000
cp = 4182
T_ref = 273
T0_top = (exp_top{2}(1)+exp_top{11}(1))/2 + 273
H_r_0 = cp * (T0_top-T_ref) * M

T_mean = zeros(n_exp_top,1);
T_hetero = zeros(n_exp_top,1);

T_mean(1) = T0_top;

H_r = H_r_0;

for i_line = 2:n_exp_top
   
    H_r = H_r + dm*cp*(exp_top{2}(i_line)+exp_top{11}(i_line) - 2*(T_mean(i_line-1)-T_ref));
    
    T_mean(i_line) = H_r / (cp * M) + T_ref;
end

plot((1:n_exp_top), T_mean, 'b-','LineWidth', 2*LW)
grid on;
hold on;

axis([0 750 285 305]);
title('T Out','FontSize',1.2*FS,'Color','black','FontWeight','bold');
ylabel('Temp (K)','Color','black','FontSize',FS);
%xlabel('Time (s)','FontSize',FS);
ax = gca;
ax.FontSize = 14;
ax.YLabel.FontSize = 20;
ax.XLabel.FontSize = 20;
ax.Title.FontSize = 20;

% 4th subplot
% ===========
subplot(2,2,4);

plot((1:n_exp_top),T_hetero , 'b-','LineWidth', 2*LW)
grid on;
hold on;

axis([0 750 0 55 ]);
title('T Hetero','FontSize',1.2*FS,'Color','black','FontWeight','bold');
ylabel('\Delta Temp (K)','Color','black','FontSize',FS);
xlabel('Time (s)','FontSize',FS);
%legend({'CSTR'},'FontSize',FS, 'Location','northeast');
ax = gca;
ax.FontSize = 14;
ax.YLabel.FontSize = 20;
ax.XLabel.FontSize = 20;
ax.Title.FontSize = 20;


%% CSRM, Exp

subplot(2,2,2); % hot top in/out

for i_probe = 2:11
    
    probe_offset = exp_top{i_probe}(1) + 273;
    
    for i_line = 1:n_exp_top
        
        exp_top{i_probe}(i_line) = exp_top{i_probe}(i_line) + 273;
        exp_top{i_probe}(i_line) = exp_top{i_probe}(i_line) + (T0_top - probe_offset);
    end
end

plot((1:750), exp_top{10}(1:750), 'k-','LineWidth', 2*LW);

subplot(2,2,4); % hot top hetero

plot((1:750), exp_top{5}(1:750)-T0_top, 'k:','LineWidth', LW);
plot((1:750), exp_top{6}(1:750)-T0_top, 'k:','LineWidth', LW);
plot((1:750), exp_top{7}(1:750)-T0_top, 'k:','LineWidth', LW);
plot((1:750), exp_top{8}(1:750)-T0_top, 'k:','LineWidth', LW);
plot((1:750), exp_top{9}(1:750)-T0_top, 'k:','LineWidth', LW);
plot((1:750), exp_top{3}(1:750)-T0_top, 'k:','LineWidth', LW);
plot((1:750), exp_top{4}(1:750)-T0_top, 'k:','LineWidth', LW);

exp_max = zeros(750, 1);
exp_min = zeros(750, 1);

for i_line = 1:750

    exp_max(i_line) = max([exp_top{5}(i_line) exp_top{6}(i_line) exp_top{7}(i_line)...
        exp_top{8}(i_line) exp_top{9}(i_line) exp_top{3}(i_line) exp_top{4}(i_line)]);

    exp_min(i_line) = min([exp_top{5}(i_line) exp_top{6}(i_line) exp_top{7}(i_line)...
        exp_top{8}(i_line) exp_top{9}(i_line) exp_top{3}(i_line) exp_top{4}(i_line)]);
    
end

plot((1:750), exp_max-exp_min, 'k--','LineWidth', 2*LW);

subplot(2,2,1); % hot bot in/out

for i_probe = 2:11
    
    probe_offset = exp_bot{i_probe}(1) + 273;
    
    for i_line = 1:n_exp_bot
        
        exp_bot{i_probe}(i_line) = exp_bot{i_probe}(i_line) + 273;
        exp_bot{i_probe}(i_line) = exp_bot{i_probe}(i_line) + (T0_bot - probe_offset);
    end
end


plot((1:750), exp_bot{10}(1:750), 'k-','LineWidth', 2*LW);

legend({'CSTR','Exp'},'FontSize',16, 'Location','northeast');

subplot(2,2,3); % hot bot hetero

plot((1:750), exp_bot{5}(1:750)-T0_bot, 'k:','LineWidth', LW);
plot((1:750), exp_bot{6}(1:750)-T0_bot, 'k:','LineWidth', LW);
plot((1:750), exp_bot{7}(1:750)-T0_bot, 'k:','LineWidth', LW);
plot((1:750), exp_bot{8}(1:750)-T0_bot, 'k:','LineWidth', LW);
plot((1:750), exp_bot{9}(1:750)-T0_bot, 'k:','LineWidth', LW);
plot((1:750), exp_bot{3}(1:750)-T0_bot, 'k:','LineWidth', LW);
plot((1:750), exp_bot{4}(1:750)-T0_bot, 'k:','LineWidth', LW);

exp_max = zeros(750, 1);
exp_min = zeros(750, 1);

for i_line = 1:750

    exp_max(i_line) = max([exp_bot{5}(i_line) exp_bot{6}(i_line) exp_bot{7}(i_line)...
        exp_bot{8}(i_line) exp_bot{9}(i_line) exp_bot{3}(i_line) exp_bot{4}(i_line)]);

    exp_min(i_line) = min([exp_bot{5}(i_line) exp_bot{6}(i_line) exp_bot{7}(i_line)...
        exp_bot{8}(i_line) exp_bot{9}(i_line) exp_bot{3}(i_line) exp_bot{4}(i_line)]);
    
end

plot((1:750), exp_max-exp_min, 'k--','LineWidth', 2*LW);

%% CSRM, Exp, CFD

subplot(2,2,1);

[n_CFD, n_tmp] = size(CFD_bot)

for i_probe = 2:11
    
    CFD_offset = T0_bot - CFD_bot(1, i_probe);
    
    for i_line = 1:n_CFD

        CFD_bot(i_line, i_probe) = CFD_bot(i_line, i_probe) + CFD_offset;
    end
end

plot(CFD_bot(1:n_CFD,1)-CFD_bot(1,1), CFD_bot(1:n_CFD,11), 'g-','LineWidth', 2*LW);

legend({'CSTR','Exp','CFD'},'FontSize',16, 'Location','northeast');

subplot(2,2,2);

[n_CFD, n_tmp] = size(CFD_top)
    
for i_probe = 2:11
    
    CFD_offset = T0_top - CFD_top(1, i_probe);
    
    for i_line = 1:n_CFD

        CFD_top(i_line, i_probe) = CFD_top(i_line, i_probe) + CFD_offset;
    end
end

plot(CFD_top(1:n_CFD,1)-CFD_top(1,1), CFD_top(1:n_CFD,11), 'g-','LineWidth', 2*LW);


subplot(2,2,4);

[n_CFD, n_tmp] = size(CFD_top)

plot(CFD_top(1:n_CFD,1)-CFD_top(1,1), CFD_top(1:n_CFD,2)-T0_top, 'g:','LineWidth', LW);
plot(CFD_top(1:n_CFD,1)-CFD_top(1,1), CFD_top(1:n_CFD,3)-T0_top, 'g:','LineWidth', LW);
plot(CFD_top(1:n_CFD,1)-CFD_top(1,1), CFD_top(1:n_CFD,4)-T0_top, 'g:','LineWidth', LW);
plot(CFD_top(1:n_CFD,1)-CFD_top(1,1), CFD_top(1:n_CFD,5)-T0_top, 'g:','LineWidth', LW);
plot(CFD_top(1:n_CFD,1)-CFD_top(1,1), CFD_top(1:n_CFD,6)-T0_top, 'g:','LineWidth', LW);
plot(CFD_top(1:n_CFD,1)-CFD_top(1,1), CFD_top(1:n_CFD,7)-T0_top, 'g:','LineWidth', LW);
plot(CFD_top(1:n_CFD,1)-CFD_top(1,1), CFD_top(1:n_CFD,8)-T0_top, 'g:','LineWidth', LW);

%plot((1:n_minmax)*750/n_minmax, CFD_top_MinMax(1:n_minmax,3) - CFD_top_MinMax(1:n_minmax,2), 'g-','LineWidth', 2*LW);

CFD_max = zeros(n_CFD, 1);
CFD_min = zeros(n_CFD, 1);

for i_line = 1:n_CFD

    CFD_max(i_line) = max([CFD_top(i_line,2) CFD_top(i_line,3) CFD_top(i_line,4)...
        CFD_top(i_line,5) CFD_top(i_line,6) CFD_top(i_line,7) CFD_top(i_line,8)]);

    CFD_min(i_line) = min([CFD_top(i_line,2) CFD_top(i_line,3) CFD_top(i_line,4)...
        CFD_top(i_line,5) CFD_top(i_line,6) CFD_top(i_line,7) CFD_top(i_line,8)]);
    
end

plot(CFD_top(1:n_CFD,1)-CFD_top(1,1), CFD_max-CFD_min, 'g--','LineWidth', 2*LW);

subplot(2,2,3);

[n_CFD, n_tmp] = size(CFD_bot)
[n_CFD, n_tmp] = size(CFD_bot)

CFD_max = zeros(n_CFD, 1);
CFD_min = zeros(n_CFD, 1);

plot(CFD_bot(1:n_CFD,1)-CFD_bot(1,1), CFD_bot(1:n_CFD,2)-T0_bot, 'g:','LineWidth', LW);
plot(CFD_bot(1:n_CFD,1)-CFD_bot(1,1), CFD_bot(1:n_CFD,3)-T0_bot, 'g:','LineWidth', LW);
plot(CFD_bot(1:n_CFD,1)-CFD_bot(1,1), CFD_bot(1:n_CFD,4)-T0_bot, 'g:','LineWidth', LW);
plot(CFD_bot(1:n_CFD,1)-CFD_bot(1,1), CFD_bot(1:n_CFD,5)-T0_bot, 'g:','LineWidth', LW);
plot(CFD_bot(1:n_CFD,1)-CFD_bot(1,1), CFD_bot(1:n_CFD,6)-T0_bot, 'g:','LineWidth', LW);
plot(CFD_bot(1:n_CFD,1)-CFD_bot(1,1), CFD_bot(1:n_CFD,7)-T0_bot, 'g:','LineWidth', LW);
plot(CFD_bot(1:n_CFD,1)-CFD_bot(1,1), CFD_bot(1:n_CFD,8)-T0_bot, 'g:','LineWidth', LW);

[n_minmax, n_tmp] = size(CFD_bot_MinMax)

%plot((1:n_minmax)*750/n_minmax, CFD_bot_MinMax(1:n_minmax,3) - CFD_bot_MinMax(1:n_minmax,2), 'g-','LineWidth', 2*LW);

for i_line = 1:n_CFD

    CFD_max(i_line) = max([CFD_bot(i_line,2) CFD_bot(i_line,3) CFD_bot(i_line,4)...
        CFD_bot(i_line,5) CFD_bot(i_line,6) CFD_bot(i_line,7) CFD_bot(i_line,8)]);

    CFD_min(i_line) = min([CFD_bot(i_line,2) CFD_bot(i_line,3) CFD_bot(i_line,4)...
        CFD_bot(i_line,5) CFD_bot(i_line,6) CFD_bot(i_line,7) CFD_bot(i_line,8)]);
    
end

plot(CFD_bot(1:n_CFD,1)-CFD_bot(1,1), CFD_max-CFD_min, 'g--','LineWidth', 2*LW);

%% CSRM, Exp, CFD, rCFD

subplot(2,2,2);

plot((1:750), rCFD_top(1:750,11), 'r-','LineWidth', 2*LW);

subplot(2,2,4);

[n_rCFD, n_tmp] = size(rCFD_top)

plot((1:750), rCFD_top(1:750,2)-T0_top, 'r:','LineWidth', LW);
plot((1:750), rCFD_top(1:750,3)-T0_top, 'r:','LineWidth', LW);
plot((1:750), rCFD_top(1:750,4)-T0_top, 'r:','LineWidth', LW);
plot((1:750), rCFD_top(1:750,5)-T0_top, 'r:','LineWidth', LW);
plot((1:750), rCFD_top(1:750,6)-T0_top, 'r:','LineWidth', LW);
plot((1:750), rCFD_top(1:750,7)-T0_top, 'r:','LineWidth', LW);
plot((1:750), rCFD_top(1:750,8)-T0_top, 'r:','LineWidth', LW);

rCFD_min = zeros(n_rCFD, 1);
rCFD_max = zeros(n_rCFD, 1);

for i_line = 1:n_rCFD

    rCFD_max(i_line) = max([rCFD_top(i_line,2) rCFD_top(i_line,3) rCFD_top(i_line,4)...
        rCFD_top(i_line,5) rCFD_top(i_line,6) rCFD_top(i_line,7) rCFD_top(i_line,8)]);

    rCFD_min(i_line) = min([rCFD_top(i_line,2) rCFD_top(i_line,3) rCFD_top(i_line,4)...
        rCFD_top(i_line,5) rCFD_top(i_line,6) rCFD_top(i_line,7) rCFD_top(i_line,8)]);
    
end

plot((1:n_rCFD), rCFD_max-rCFD_min, 'r--','LineWidth', 2*LW);

subplot(2,2,1);

plot((1:750), rCFD_bot(1:750,11), 'r-','LineWidth', 2*LW);

legend({'CSTR','Exp','CFD','rCFD'},'FontSize',16, 'Location','northeast');

subplot(2,2,3);

plot((1:750), rCFD_bot(1:750,2)-T0_bot, 'r:','LineWidth', LW);
plot((1:750), rCFD_bot(1:750,3)-T0_bot, 'r:','LineWidth', LW);
plot((1:750), rCFD_bot(1:750,4)-T0_bot, 'r:','LineWidth', LW);
plot((1:750), rCFD_bot(1:750,5)-T0_bot, 'r:','LineWidth', LW);
plot((1:750), rCFD_bot(1:750,6)-T0_bot, 'r:','LineWidth', LW);
plot((1:750), rCFD_bot(1:750,7)-T0_bot, 'r:','LineWidth', LW);
plot((1:750), rCFD_bot(1:750,8)-T0_bot, 'r:','LineWidth', LW);

for i_line = 1:n_rCFD

    rCFD_max(i_line) = max([rCFD_bot(i_line,2) rCFD_bot(i_line,3) rCFD_bot(i_line,4)...
        rCFD_bot(i_line,5) rCFD_bot(i_line,6) rCFD_bot(i_line,7) rCFD_bot(i_line,8)]);

    rCFD_min(i_line) = min([rCFD_bot(i_line,2) rCFD_bot(i_line,3) rCFD_bot(i_line,4)...
        rCFD_bot(i_line,5) rCFD_bot(i_line,6) rCFD_bot(i_line,7) rCFD_bot(i_line,8)]);
    
end

plot((1:n_rCFD), rCFD_max-rCFD_min, 'r--','LineWidth', 2*LW);

%%

figure(10);

subplot(1,2,1);

plot((1:750), exp_bot{2}(1:750), 'r-','LineWidth', 6*LW);

grid on;

axis([0 750 280 365 ]);
title('T_i_n','FontSize',1.2*FS,'Color','black','FontWeight','bold');
ylabel('Temp (K)','Color','black','FontSize',FS);
xlabel('Time (s)','FontSize',FS);
xticks(0:250:750);
yticks(280:30:390);
ax = gca;
ax.FontSize = 30;
ax.YLabel.FontSize = 36;
ax.XLabel.FontSize = 36;
ax.Title.FontSize = 36;

subplot(1,2,2);

plot((1:750), exp_top{11}(1:750), 'r-','LineWidth', 6*LW);

grid on;

axis([0 750 280 365 ]);
title('T_i_n','FontSize',1.2*FS,'Color','black','FontWeight','bold');
ylabel('Temp (K)','Color','black','FontSize',FS);
xlabel('Time (s)','FontSize',FS);
xticks(0:250:750);
yticks(280:30:390);
ax = gca;
ax.FontSize = 30;
ax.YLabel.FontSize = 36;
ax.XLabel.FontSize = 36;
ax.Title.FontSize = 36;


