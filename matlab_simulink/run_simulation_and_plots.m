%% RUN_SIMULATION_AND_PLOTS
% Builds the Simulink model, runs comparative simulations (Classical LQR vs
% Robust Asymptotic Inverter with sgn and sat(s/eps)), exports high-DPI
% Russian-labeled plots, Simulink block diagram, and JSON metrics.

clear; clc; close all;
outDir = fileparts(mfilename('fullpath'));
cd(outDir);
figDir = fullfile(outDir, 'figures');
if ~exist(figDir, 'dir'); mkdir(figDir); end

%% 1. Nominal Vehicle Parameters (Table 1)
m  = 1500;     % kg
Iz = 2420;     % kg*m^2
a  = 1.25;     % m
b  = 1.40;     % m
Cf = 44000;    % N/rad
Cr = 47000;    % N/rad
vx = 60 / 3.6; % 16.6667 m/s (60 km/h)

%% 2. Classical LQR Gain on Nominal 2-DOF Error Model
% z = [ey; ey_dot; epsi; epsi_dot]
A = [0, 1, 0, 0;
     0, -(Cf+Cr)/(m*vx), (Cf+Cr)/m, -(a*Cf-b*Cr)/(m*vx);
     0, 0, 0, 1;
     0, -(a*Cf-b*Cr)/(Iz*vx), (a*Cf-b*Cr)/Iz, -(a^2*Cf+b^2*Cr)/(Iz*vx)];
B = [0; Cf/m; 0; a*Cf/Iz];

Q = diag([12, 1.5, 18, 1.5]);
R = 35;

if exist('lqr', 'file')
    K_lqr = lqr(A, B, Q, R);
else
    % Pure MATLAB CARE solver via Hamiltonian Schur decomposition
    H = [A, -B*(R\B'); -Q, -A'];
    [U, ~] = schur(H, 'real');
    [U, ~] = ordschur(U, schur(H, 'real'), 'lhp');
    P = U(5:8, 1:4) / U(1:4, 1:4);
    K_lqr = R \ (B' * P);
end
fprintf('Computed LQR gain K_lqr = [%.4f, %.4f, %.4f, %.4f]\n', K_lqr);

%% 3. Robust Asymptotic Inverter Parameters
alpha_inv = 3.0;  % Hurwitz sliding surface parameter (s^-1)
K_inv     = 5.5;  % Robust gain K > sup |D(t)| (m/s^2)
eps_sat   = 0.08; % Boundary layer thickness for sat(s/eps)

% Push parameters to base workspace for Simulink
assignin('base', 'K_lqr', K_lqr);
assignin('base', 'alpha_inv', alpha_inv);
assignin('base', 'K_inv', K_inv);
assignin('base', 'eps_sat', eps_sat);

%% 4. Build Simulink Model & Export Block Diagram
modelName = 'vehicle_robust_inversion';
build_simulink_model(modelName);

% Export Simulink diagram as high-res PNG
print(['-s' modelName], '-dpng', '-r300', fullfile(figDir, 'simulink_model_diagram.png'));

%% 5. Run Simulation 1: Discontinuous sgn(s) (Exact Theoretical Eq. 9)
assignin('base', 'use_sat', 0);
simSgn = sim(modelName);

t       = simSgn.tout(:);
N       = numel(t);
ref     = extract2D(simSgn.sim_ref, N);     % [X, Yref, psid, rd]
dist    = extract2D(simSgn.sim_dist, N);    % [dy, dr, Cf_act, Cr_act, v_wind]
x_sgn   = extract2D(simSgn.sim_x_rob, N);   % [ey, epsi, vy, r]
u_sgn   = extract2D(simSgn.sim_u_rob, N);   % [delta, s, ey_dot]
x_lqr   = extract2D(simSgn.sim_x_lqr, N);   % [ey, epsi, vy, r]
u_lqr   = extract2D(simSgn.sim_u_lqr, N);   % [delta, 0, ey_dot]

%% 6. Run Simulation 2: Smooth sat(s/eps) (Chattering-Free Practical Implementation)
assignin('base', 'use_sat', 1);
simSat = sim(modelName);

x_sat   = extract2D(simSat.sim_x_rob, N);
u_sat   = extract2D(simSat.sim_u_rob, N);

close_system(modelName, 0);

%% 7. Reconstruct Global 2D Trajectories (Frenet-Serret)
X_ref = ref(:,1); Y_ref = ref(:,2); psid = ref(:,3); rd = ref(:,4);

X_lqr = X_ref - x_lqr(:,1) .* sin(psid);
Y_lqr = Y_ref + x_lqr(:,1) .* cos(psid);

X_sgn = X_ref - x_sgn(:,1) .* sin(psid);
Y_sgn = Y_ref + x_sgn(:,1) .* cos(psid);

X_sat = X_ref - x_sat(:,1) .* sin(psid);
Y_sat = Y_ref + x_sat(:,1) .* cos(psid);

%% 8. Quantitative Metrics
metrics = struct();
metrics.vx_kmh       = 60.0;
metrics.vx_ms        = vx;
metrics.alpha_inv    = alpha_inv;
metrics.K_inv        = K_inv;
metrics.eps_sat      = eps_sat;
metrics.K_lqr        = K_lqr;
metrics.v_wind_max   = max(abs(dist(:,5)));
metrics.dy_max_N     = max(abs(dist(:,1)));
metrics.Cf_min_Nrad  = min(dist(:,3));
metrics.Cr_min_Nrad  = min(dist(:,4));

% Lateral error ey (m)
metrics.lqr_ey_max   = max(abs(x_lqr(:,1)));
metrics.lqr_ey_rmse  = sqrt(mean(x_lqr(:,1).^2));
metrics.sgn_ey_max   = max(abs(x_sgn(:,1)));
metrics.sgn_ey_rmse  = sqrt(mean(x_sgn(:,1).^2));
metrics.sat_ey_max   = max(abs(x_sat(:,1)));
metrics.sat_ey_rmse  = sqrt(mean(x_sat(:,1).^2));

% Heading error epsi (deg)
metrics.lqr_epsi_max_deg  = max(abs(x_lqr(:,2))) * 180/pi;
metrics.lqr_epsi_rmse_deg = sqrt(mean((x_lqr(:,2)*180/pi).^2));
metrics.sgn_epsi_max_deg  = max(abs(x_sgn(:,2))) * 180/pi;
metrics.sgn_epsi_rmse_deg = sqrt(mean((x_sgn(:,2)*180/pi).^2));
metrics.sat_epsi_max_deg  = max(abs(x_sat(:,2))) * 180/pi;
metrics.sat_epsi_rmse_deg = sqrt(mean((x_sat(:,2)*180/pi).^2));

% Steering angle delta (deg) and Total Variation (chattering index)
metrics.lqr_delta_max_deg = max(abs(u_lqr(:,1))) * 180/pi;
metrics.sgn_delta_max_deg = max(abs(u_sgn(:,1))) * 180/pi;
metrics.sat_delta_max_deg = max(abs(u_sat(:,1))) * 180/pi;

metrics.lqr_tv_deg = sum(abs(diff(u_lqr(:,1) * 180/pi)));
metrics.sgn_tv_deg = sum(abs(diff(u_sgn(:,1) * 180/pi)));
metrics.sat_tv_deg = sum(abs(diff(u_sat(:,1) * 180/pi)));

% Improvement percentages (Robust sat vs LQR, and Robust sgn vs LQR)
metrics.ey_reduction_sat_pct = (1 - metrics.sat_ey_max / metrics.lqr_ey_max) * 100;
metrics.ey_ratio_sat         = metrics.lqr_ey_max / metrics.sat_ey_max;
metrics.ey_reduction_sgn_pct = (1 - metrics.sgn_ey_max / metrics.lqr_ey_max) * 100;
metrics.ey_ratio_sgn         = metrics.lqr_ey_max / max(metrics.sgn_ey_max, 1e-6);

fprintf('\n================ SIMULATION METRICS SUMMARY ================\n');
fprintf('LQR:          max|ey|=%.4f m, RMSE(ey)=%.4f m, max|epsi|=%.2f deg, max|delta|=%.2f deg, TV=%.1f deg\n', ...
    metrics.lqr_ey_max, metrics.lqr_ey_rmse, metrics.lqr_epsi_max_deg, metrics.lqr_delta_max_deg, metrics.lqr_tv_deg);
fprintf('Robust (sat): max|ey|=%.4f m, RMSE(ey)=%.4f m, max|epsi|=%.2f deg, max|delta|=%.2f deg, TV=%.1f deg\n', ...
    metrics.sat_ey_max, metrics.sat_ey_rmse, metrics.sat_epsi_max_deg, metrics.sat_delta_max_deg, metrics.sat_tv_deg);
fprintf('Robust (sgn): max|ey|=%.4f m, RMSE(ey)=%.4f m, max|epsi|=%.2f deg, max|delta|=%.2f deg, TV=%.1f deg\n', ...
    metrics.sgn_ey_max, metrics.sgn_ey_rmse, metrics.sgn_epsi_max_deg, metrics.sgn_delta_max_deg, metrics.sgn_tv_deg);
fprintf('Error reduction (sat vs LQR): %.1f%% (%.2fx lower)\n', metrics.ey_reduction_sat_pct, metrics.ey_ratio_sat);
fprintf('============================================================\n');

save(fullfile(outDir, 'simulation_results.mat'), 't', 'ref', 'dist', 'x_lqr', 'u_lqr', 'x_sgn', 'u_sgn', 'x_sat', 'u_sat', 'metrics');
fid = fopen(fullfile(outDir, 'simulation_results.json'), 'w');
fprintf(fid, '%s', jsonencode(metrics, 'PrettyPrint', true));
fclose(fid);

%% 9. Generate High-DPI Russian-Labeled Figures for Presentation
cBlue   = [0.15, 0.15, 0.62]; % MSU Deep Blue (#26269E)
cOrange = [0.82, 0.35, 0.05]; % LQR Orange (#D1590D)
cGreen  = [0.08, 0.52, 0.35]; % Robust Green (#148559)
cGray   = [0.35, 0.35, 0.38];

set(0, 'DefaultAxesFontName', 'DejaVu Sans');
set(0, 'DefaultTextFontName', 'DejaVu Sans');

% --- Figure 1: 2D Double Lane Change Trajectory ---
fig1 = figure('Visible', 'off', 'Units', 'inches', 'Position', [0 0 8.5 4.2], 'Color', 'w');
plot(X_ref, Y_ref, '--', 'Color', cGray, 'LineWidth', 2.0, 'DisplayName', 'Опорная траектория'); hold on;
plot(X_lqr, Y_lqr, '-',  'Color', cOrange, 'LineWidth', 2.0, 'DisplayName', sprintf('Классический LQR (макс. |e_y| = %.3f м)', metrics.lqr_ey_max));
plot(X_sat, Y_sat, '-',  'Color', cBlue, 'LineWidth', 2.2, 'DisplayName', sprintf('Робастный инвертор sat (макс. |e_y| = %.3f м)', metrics.sat_ey_max));
grid on; box on;
xlabel('Продольная координата X, м', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Боковая координата Y, м', 'FontSize', 11, 'FontWeight', 'bold');
title('Траектория манёвра «двойная смена полосы» (v_x = 60 км/ч)', 'FontSize', 12, 'FontWeight', 'bold');
legend('Location', 'northwest', 'FontSize', 9.5);
xlim([0 235]); ylim([-0.6 4.4]);

% Zoomed inset around peak lateral deviation
axIn = axes('Position', [0.58 0.22 0.28 0.36]);
box on; hold on; grid on;
plot(X_ref, Y_ref, '--', 'Color', cGray, 'LineWidth', 1.8);
plot(X_lqr, Y_lqr, '-',  'Color', cOrange, 'LineWidth', 1.8);
plot(X_sat, Y_sat, '-',  'Color', cBlue, 'LineWidth', 2.0);
xlim([55 95]); ylim([2.8 4.15]);
title('Увеличенный фрагмент', 'FontSize', 8.5, 'FontWeight', 'bold');
set(axIn, 'FontSize', 8);
exportgraphics(fig1, fullfile(figDir, 'fig1_trajectory_dlc.png'), 'Resolution', 300);
close(fig1);

% --- Figure 2: Lateral Error e_y(t) and Heading Error e_psi(t) ---
fig2 = figure('Visible', 'off', 'Units', 'inches', 'Position', [0 0 8.5 5.0], 'Color', 'w');
subplot(2,1,1);
plot(t, x_lqr(:,1), '-', 'Color', cOrange, 'LineWidth', 1.9, 'DisplayName', sprintf('LQR (макс. %.3f м)', metrics.lqr_ey_max)); hold on;
plot(t, x_sat(:,1), '-', 'Color', cBlue,   'LineWidth', 2.1, 'DisplayName', sprintf('Робастный инвертор sat (макс. %.3f м)', metrics.sat_ey_max));
plot(t, x_sgn(:,1), ':', 'Color', cGreen,  'LineWidth', 1.8, 'DisplayName', sprintf('Робастный инвертор sgn (макс. %.4f м)', metrics.sgn_ey_max));
yline(0, '--', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
grid on; box on;
ylabel('Боковая ошибка e_y, м', 'FontSize', 10.5, 'FontWeight', 'bold');
title('Ошибки траекторного слежения при боковом ветре до 15 м/с и дрейфе C_f, C_r', 'FontSize', 11.5, 'FontWeight', 'bold');
legend('Location', 'northeast', 'FontSize', 9);
xlim([0 14]);

subplot(2,1,2);
plot(t, x_lqr(:,2)*180/pi, '-', 'Color', cOrange, 'LineWidth', 1.9, 'DisplayName', sprintf('LQR (макс. %.2f°)', metrics.lqr_epsi_max_deg)); hold on;
plot(t, x_sat(:,2)*180/pi, '-', 'Color', cBlue,   'LineWidth', 2.1, 'DisplayName', sprintf('Робастный инвертор sat (макс. %.2f°)', metrics.sat_epsi_max_deg));
yline(0, '--', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
grid on; box on;
xlabel('Время t, с', 'FontSize', 10.5, 'FontWeight', 'bold');
ylabel('Угловая ошибка e_\psi, град', 'FontSize', 10.5, 'FontWeight', 'bold');
legend('Location', 'northeast', 'FontSize', 9);
xlim([0 14]);
exportgraphics(fig2, fullfile(figDir, 'fig2_lateral_heading_errors.png'), 'Resolution', 300);
close(fig2);

% --- Figure 3: Steering Angle delta(t) & Sliding Surface s(t) ---
fig3 = figure('Visible', 'off', 'Units', 'inches', 'Position', [0 0 8.5 5.0], 'Color', 'w');
subplot(2,1,1);
plot(t, u_sgn(:,1)*180/pi, '-', 'Color', [0.70 0.85 0.78], 'LineWidth', 0.8, 'DisplayName', 'Робастный инвертор (sgn — дребезг)'); hold on;
plot(t, u_lqr(:,1)*180/pi, '--', 'Color', cOrange, 'LineWidth', 1.8, 'DisplayName', 'Классический LQR');
plot(t, u_sat(:,1)*180/pi, '-', 'Color', cBlue,   'LineWidth', 2.0, 'DisplayName', 'Робастный инвертор (sat(s/\epsilon) — гладкий)');
grid on; box on;
ylabel('Угол поворота \delta, град', 'FontSize', 10.5, 'FontWeight', 'bold');
title('Управляющее воздействие \delta(t) и скользящая переменная s(t)', 'FontSize', 11.5, 'FontWeight', 'bold');
legend('Location', 'northeast', 'FontSize', 9);
xlim([0 14]);

subplot(2,1,2);
plot(t, u_sat(:,2), '-', 'Color', cBlue,  'LineWidth', 1.8, 'DisplayName', 's(t) при sat(s/\epsilon)'); hold on;
plot(t, u_sgn(:,2), '-', 'Color', cGreen, 'LineWidth', 1.2, 'DisplayName', 's(t) при sgn(s)');
yline( eps_sat, '--', 'Color', cGray, 'LineWidth', 1.0, 'DisplayName', 'Пограничный слой \pm\epsilon');
yline(-eps_sat, '--', 'Color', cGray, 'LineWidth', 1.0, 'HandleVisibility', 'off');
grid on; box on;
xlabel('Время t, с', 'FontSize', 10.5, 'FontWeight', 'bold');
ylabel('s(t) = e_y'' + \alpha e_y, м/с', 'FontSize', 10.5, 'FontWeight', 'bold');
legend('Location', 'northeast', 'FontSize', 9);
xlim([0 14]);
exportgraphics(fig3, fullfile(figDir, 'fig3_steering_sliding.png'), 'Resolution', 300);
close(fig3);

% --- Figure 4: Crosswind Disturbance & Tire Stiffness Variation ---
fig4 = figure('Visible', 'off', 'Units', 'inches', 'Position', [0 0 8.5 4.8], 'Color', 'w');
subplot(2,1,1);
yyaxis left
plot(t, dist(:,5), '-', 'Color', cBlue, 'LineWidth', 2.0);
ylabel('Скорость ветра v_{wind}, м/с', 'FontSize', 10, 'FontWeight', 'bold');
ylim([-18 18]);
yyaxis right
plot(t, dist(:,1), '--', 'Color', cOrange, 'LineWidth', 1.8);
ylabel('Боковая сила d_y(t), Н', 'FontSize', 10, 'FontWeight', 'bold');
grid on; box on;
title('Профиль внешних возмущений и вариации жёсткости шин в Simulink', 'FontSize', 11.5, 'FontWeight', 'bold');
legend({'Скорость бокового ветра v_{wind}', 'Аэродинамическая сила d_y(t)'}, 'Location', 'northeast', 'FontSize', 9);
xlim([0 14]);

subplot(2,1,2);
plot(t, dist(:,3)/1000, '-',  'Color', cBlue,   'LineWidth', 2.0, 'DisplayName', 'C_f(t) передняя ось (ном. 44 кН/рад)'); hold on;
plot(t, dist(:,4)/1000, '--', 'Color', cGreen,  'LineWidth', 2.0, 'DisplayName', 'C_r(t) задняя ось (ном. 47 кН/рад)');
yline(44, ':', 'Color', cBlue,  'HandleVisibility', 'off');
yline(47, ':', 'Color', cGreen, 'HandleVisibility', 'off');
grid on; box on;
xlabel('Время t, с', 'FontSize', 10.5, 'FontWeight', 'bold');
ylabel('Жёсткость увода, кН/рад', 'FontSize', 10.5, 'FontWeight', 'bold');
legend('Location', 'southeast', 'FontSize', 9);
xlim([0 14]); ylim([24 52]);
exportgraphics(fig4, fullfile(figDir, 'fig4_disturbances_stiffness.png'), 'Resolution', 300);
close(fig4);

fprintf('All figures exported successfully to: %s\n', figDir);

function M = extract2D(raw, N)
    A = squeeze(raw);
    if size(A, 1) == N
        M = A;
    elseif size(A, 2) == N
        M = A.';
    else
        M = reshape(A, [], N).';
    end
end
