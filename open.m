%% Temporal simplicial Kuramoto (pure 2-simplex coupling)

clear; clc; close all;

%% -------------------- Global style  --------------------
FONT_NAME = 'Times New Roman';
FONTSZ    = 20;
LW        = 1.6;
MS        = 5;
TITLE_SCALE = 1.;

set(groot,'defaultAxesFontName',FONT_NAME);
set(groot,'defaultTextFontName',FONT_NAME);
set(groot,'defaultAxesFontSize',FONTSZ);
set(groot,'defaultTextFontSize',FONTSZ);
set(groot,'defaultLineLineWidth',LW);

%% -------------------- Reproducibility --------------------
rng(1);

%% -------------------- Base model parameters --------------------
P = struct();

P.N      = 500;
P.mTri   = 10;
P.dt     = 0.03;
P.a_min  = 0.05;
P.gamma  = 2.6;

P.sigma_w = 0.3;

P.Kmin   = 0;
P.Kmax   = 40;

P.microSteps = 5;

P.A_smooth_win = 5;

P.nK     = 37;
P.Ttrans = 500;
P.Tmeas  = 220;
P.nReal  = 1;

%% -------------------- Main hysteresis run --------------------
[Klist, RU, RD, R2U, R2D, A_base, aux] = run_hysteresis(P);

fprintf('\nBase parameters hysteresis area A = %.6f\n', A_base);

%% -------------------- 1D parameter scans (A vs dt) and (A vs gamma) --------------------
dt_list = [0.008 0.010 0.015 0.02 0.03 0.05];
gamma_list = [2.1 2.3 2.6 3.0 3.5];

P_scan = P;
P_scan.nK     = 29; 
P_scan.Ttrans = 500; 
P_scan.Tmeas  = 220;

A_dt = zeros(size(dt_list));
for ii = 1:numel(dt_list)
    P_scan.dt = dt_list(ii);
    [~,~,~,~,~,A_dt(ii)] = run_hysteresis(P_scan);
    fprintf('Scan dt=%.4f -> A=%.6f\n', P_scan.dt, A_dt(ii));
end

A_g = zeros(size(gamma_list));
P_scan.dt = P.dt;
for ii = 1:numel(gamma_list)
    P_scan.gamma = gamma_list(ii);
    [~,~,~,~,~,A_g(ii)] = run_hysteresis(P_scan);
    fprintf('Scan gamma=%.3f -> A=%.6f\n', P_scan.gamma, A_g(ii));
end

%% -------------------- Extra diagnostics --------------------
a_base = activity_rank_powerlaw(P.N, P.a_min, P.gamma);
omega_base = P.sigma_w * randn(P.N,1);

statsSteps = 800;
stats = collect_temporal_stats(P, a_base, statsSteps);

K_low  = aux.Kjump_guess_low;
K_high = aux.Kjump_guess_high;

theta_low  = aux.theta_low_snapshot;
theta_high = aux.theta_high_snapshot;

[ztraj_low,  rtraj_low]  = get_z1_trajectory_from_theta(P, a_base, omega_base, aux.theta0_low_for_traj,  K_low,  700);
[ztraj_high, rtraj_high] = get_z1_trajectory_from_theta(P, a_base, omega_base, aux.theta0_high_for_traj, K_high, 700);

%% -------------------- Multi-curve comparisons --------------------
dt_cmp = [0.008 0.01 0.03];
g_cmp  = [2.3 2.6 3.5];

P_cmp = P;
P_cmp.nK = 25; 
P_cmp.Ttrans = 500; 
P_cmp.Tmeas = 220;

curves_dt = cell(numel(dt_cmp), 1);
for ii = 1:numel(dt_cmp)
    P_cmp.dt = dt_cmp(ii);
    [Kc, RUc, RDc] = run_hysteresis_brief(P_cmp);
    curves_dt{ii} = struct('dt',dt_cmp(ii),'K',Kc,'RU',RUc,'RD',RDc);
end

P_cmp.dt = P.dt;
curves_g = cell(numel(g_cmp), 1);
for ii = 1:numel(g_cmp)
    P_cmp.gamma = g_cmp(ii);
    [Kc, RUc, RDc] = run_hysteresis_brief(P_cmp);
    curves_g{ii} = struct('gamma',g_cmp(ii),'K',Kc,'RU',RUc,'RD',RDc);
end

%% -------------------- 2D heatmap: A over (dt, gamma) grid --------------------
dt_grid    = linspace(0.008, 0.05, 11);
gamma_grid = linspace(2.1, 3.5, 11);

A_grid = zeros(numel(gamma_grid), numel(dt_grid));
P_grid = P;
P_grid.nK = 23; 
P_grid.Ttrans = 550; 
P_grid.Tmeas = 220;

for ig = 1:numel(gamma_grid)
    for id = 1:numel(dt_grid)
        P_grid.gamma = gamma_grid(ig);
        P_grid.dt    = dt_grid(id);
        [~,~,~,~,~,A_grid(ig,id)] = run_hysteresis(P_grid);
        fprintf('Grid gamma=%.3f, dt=%.4f -> A=%.6f\n', P_grid.gamma, P_grid.dt, A_grid(ig,id));
    end
end

%% -------------------- Mean-field self-consistency --------------------
alpha_list = linspace(0, 20, 120);
mf = meanfield_fixedpoints(alpha_list, P.sigma_w);

%% ======================================================================
%% FIGURES (Grouped)
%% ======================================================================

%% Fig.1: Main paper results
fig1 = figure('Color','w','Name','Fig.1 Main Results');
tiledlayout(fig1,2,2,'TileSpacing','compact','Padding','compact');

nexttile; box on; hold on;
plot(Klist, RU, 'o-','MarkerSize',MS);
plot(Klist, RD, 's-','MarkerSize',MS);
xlabel('Coupling strength');
ylabel('Time-averaged coherence');
legend({'Forward','Backward'},'Location','southeast');

nexttile; box on; hold on;
plot(Klist, R2U, 'o-','MarkerSize',MS);
plot(Klist, R2D, 's-','MarkerSize',MS);
xlabel('Coupling strength');
ylabel('Second-harmonic coherence');
legend({'Forward','Backward'},'Location','southeast');

nexttile; box on; hold on;
plot(dt_list, A_dt, 'o-','MarkerSize',MS);
xlabel('Switching scale');
ylabel('Hysteresis area');

nexttile; box on; hold on;
plot(gamma_list, A_g, 'o-','MarkerSize',MS);
xlabel('Activity heterogeneity exponent');
ylabel('Hysteresis area');

apply_axes_style(fig1, FONT_NAME, FONTSZ);
drawnow

%% Fig.2: Time series near transition
fig2 = figure('Color','w','Name','Fig.2 Time Series Near Jump');
tiledlayout(fig2,1,2,'TileSpacing','compact','Padding','compact');

nexttile; box on;
plot(aux.ts_low, aux.r_low, '-');
xlabel('Time step'); ylabel('Coherence');

nexttile; box on;
plot(aux.ts_high, aux.r_high, '-');
xlabel('Time step'); ylabel('Coherence');

apply_axes_style(fig2, FONT_NAME, FONTSZ);
drawnow

%% Fig.3: Temporal simplicial statistics
fig3 = figure('Color','w','Name','Fig.3 Temporal Simplicial Statistics');
tiledlayout(fig3,2,2,'TileSpacing','compact','Padding','compact');

nexttile; box on;
edges = logspace(log10(min(a_base)), log10(max(a_base)+eps), 25);
histogram(a_base, edges, 'Normalization','pdf');
set(gca,'XScale','log'); set(gca,'YScale','log');
xlabel('Activity'); ylabel('PDF');

nexttile; box on;
[a_sorted, idxs] = sort(a_base,'ascend');
ccdf = 1 - ( (1:P.N)' / P.N );
plot(a_sorted, ccdf, '-');
set(gca,'XScale','log'); set(gca,'YScale','log');
xlabel('Activity'); ylabel('CCDF');

nexttile; box on;
histogram(stats.M_triangles, 'Normalization','pdf');
xlabel('Triangles per step'); ylabel('PDF');

nexttile; box on; hold on;
plot(a_base, stats.mean_deg2_by_node, '.', 'MarkerSize', 8);
set(gca,'XScale','log');
xlabel('Activity'); ylabel('Mean 2-simplex degree');

apply_axes_style(fig3, FONT_NAME, FONTSZ);
drawnow

%% Fig.4: Phase structure and complex-plane geometry
fig4 = figure('Color','w','Name','Fig.4 Phase Snapshots and Complex Plane');
tiledlayout(fig4,2,2,'TileSpacing','compact','Padding','compact');

nBinsPolar = 36;
[counts_low,  edges_low]  = histcounts(mod(theta_low,2*pi),  nBinsPolar, 'Normalization','probability');
[counts_high, edges_high] = histcounts(mod(theta_high,2*pi), nBinsPolar, 'Normalization','probability');
rmax_polar = 1.05 * max([counts_low(:); counts_high(:); 1e-3]);
rticks_polar = linspace(0, rmax_polar, 4);

nexttile;
polarhistogram(theta_low, nBinsPolar, 'Normalization','probability');
pax = gca;
pax.FontName = FONT_NAME;
pax.FontSize = 20;
pax.ThetaAxis.FontSize = 20;
pax.RAxis.FontSize    = 20;
th = title('Phase snapshot below jump');
set(th,'FontName',FONT_NAME,'FontSize',round(FONTSZ*TITLE_SCALE));

nexttile;
polarhistogram(theta_high, nBinsPolar, 'Normalization','probability');
pax = gca;
pax.FontName = FONT_NAME;
pax.FontSize = 20;
pax.ThetaAxis.FontSize = 20;
pax.RAxis.FontSize    = 20;
th = title('Phase snapshot above jump');
set(th,'FontName',FONT_NAME,'FontSize',round(FONTSZ*TITLE_SCALE));

nexttile; box on; hold on;
plot(real(ztraj_low), imag(ztraj_low), '-');
plot(real(ztraj_low(1)), imag(ztraj_low(1)), 'o','MarkerSize',MS);
xlabel('Re(z_1)'); ylabel('Im(z_1)');
axis equal;

nexttile; box on; hold on;
plot(real(ztraj_high), imag(ztraj_high), '-');
plot(real(ztraj_high(1)), imag(ztraj_high(1)), 'o','MarkerSize',MS);
xlabel('Re(z_1)'); ylabel('Im(z_1)');
axis equal;

apply_axes_style(fig4, FONT_NAME, FONTSZ);
drawnow

%% Fig.5: Multi-curve comparisons supporting the narrative
fig5 = figure('Color','w','Name','Fig.5 Multi-curve Comparisons');
tiledlayout(fig5,1,2,'TileSpacing','compact','Padding','compact');

nexttile; box on; hold on;
for ii = 1:numel(curves_dt)
    c = curves_dt{ii};
    plot(c.K, c.RU, 'o-','MarkerSize',MS);
    plot(c.K, c.RD, 's-','MarkerSize',MS);
end
xlabel('Coupling strength'); ylabel('Time-averaged coherence'); 
ylim([0 1.02]);
lg = cell(1, 2*numel(curves_dt));
for ii = 1:numel(curves_dt)
    lg{2*ii-1} = ['Forward, dt=', num2str(curves_dt{ii}.dt)];
    lg{2*ii}   = ['Backward, dt=', num2str(curves_dt{ii}.dt)];
end
legend(lg,'Location','southeast');

nexttile; box on; hold on;
for ii = 1:numel(curves_g)
    c = curves_g{ii};
    plot(c.K, c.RU, 'o-','MarkerSize',MS);
    plot(c.K, c.RD, 's-','MarkerSize',MS);
end
xlabel('Coupling strength'); ylabel('Time-averaged coherence');
ylim([0 1.02]);
lg = cell(1, 2*numel(curves_g));
for ii = 1:numel(curves_g)
    lg{2*ii-1} = ['Forward, \gamma=', num2str(curves_g{ii}.gamma)];
    lg{2*ii}   = ['Backward, \gamma=', num2str(curves_g{ii}.gamma)];
end
legend(lg,'Location','southeast');

apply_axes_style(fig5, FONT_NAME, FONTSZ);
drawnow

%% Fig.6: 2D heatmap of hysteresis area A(dt, gamma)
fig6 = figure('Color','w','Name','Fig.6 Hysteresis Heatmap');
tiledlayout(fig6,1,2,'TileSpacing','compact','Padding','compact');

nexttile; box on;
imagesc(dt_grid, gamma_grid, A_grid);
set(gca,'YDir','normal');
xlabel('Switching scale'); ylabel('Activity heterogeneity exponent');
colorbar;

nexttile; box on;
contourf(dt_grid, gamma_grid, A_grid, 12);
xlabel('Switching scale'); ylabel('Activity heterogeneity exponent');
colorbar;

apply_axes_style(fig6, FONT_NAME, FONTSZ);
drawnow

%% Fig.7: Mean-field fixed points illustration (fast-switching theory)
fig7 = figure('Color','w','Name','Fig.7 Mean-field Self-consistency');
tiledlayout(fig7,1,2,'TileSpacing','compact','Padding','compact');

nexttile; box on; hold on;
plot(mf.alpha, mf.r_all, '.', 'MarkerSize', 14);
xlabel('Effective coupling (α)');
ylabel('Fixed points of coherence');

nexttile; box on; hold on;
plot(mf.alpha_stable, mf.r_stable, '.', 'MarkerSize', 14);
xlabel('Effective coupling (α)');
ylabel('Stable fixed points (heuristic)');

apply_axes_style(fig7, FONT_NAME, FONTSZ);
drawnow


%% =======================================================================
%% Local functions
%% =======================================================================

function [Klist, RU, RD, R2U, R2D, A, aux] = run_hysteresis(P)
% Full hysteresis run returning r and r2, plus auxiliary time series.

    Klist = linspace(P.Kmin, P.Kmax, P.nK);

    RU_all  = zeros(P.nReal, P.nK);
    RD_all  = zeros(P.nReal, P.nK);
    R2U_all = zeros(P.nReal, P.nK);
    R2D_all = zeros(P.nReal, P.nK);

    aux = struct();
    aux.r_low = []; aux.r_high = [];
    aux.ts_low = []; aux.ts_high = [];
    aux.Kjump_guess_low = NaN; aux.Kjump_guess_high = NaN;
    aux.theta_low_snapshot = [];
    aux.theta_high_snapshot = [];
    aux.theta0_low_for_traj = [];
    aux.theta0_high_for_traj = [];

    for rr = 1:P.nReal
        a = activity_rank_powerlaw(P.N, P.a_min, P.gamma);
        omega = P.sigma_w * randn(P.N,1);

        theta = 2*pi*rand(P.N,1);

        RU  = zeros(1, P.nK);
        R2U = zeros(1, P.nK);
        theta_end_forward = cell(1, P.nK);

        for kk = 1:P.nK
            K2 = Klist(kk);

            for t = 1:P.Ttrans
                theta = macro_step_2simplex(theta, omega, a, K2, P);
            end

            r_sum = 0; r2_sum = 0;
            for t = 1:P.Tmeas
                theta = macro_step_2simplex(theta, omega, a, K2, P);
                [r, r2] = order_parameters(theta);
                r_sum  = r_sum  + r;
                r2_sum = r2_sum + r2;
            end
            RU(kk)  = r_sum  / P.Tmeas;
            R2U(kk) = r2_sum / P.Tmeas;
            if rr == 1
                theta_end_forward{kk} = theta;
            end
        end

        psi0 = 2*pi*rand();
        theta = mod(psi0 + 0.02*randn(P.N,1), 2*pi);

        for t = 1:(2*P.Ttrans)
            theta = macro_step_2simplex(theta, omega, a, P.Kmax, P);
        end

        RD  = zeros(1, P.nK);
        R2D = zeros(1, P.nK);
        theta_end_backward = cell(1, P.nK);

        for kk = P.nK:-1:1
            K2 = Klist(kk);

            for t = 1:P.Ttrans
                theta = macro_step_2simplex(theta, omega, a, K2, P);
            end

            r_sum = 0; r2_sum = 0;
            for t = 1:P.Tmeas
                theta = macro_step_2simplex(theta, omega, a, K2, P);
                [r, r2] = order_parameters(theta);
                r_sum  = r_sum  + r;
                r2_sum = r2_sum + r2;
            end
            RD(kk)  = r_sum  / P.Tmeas;
            R2D(kk) = r2_sum / P.Tmeas;

            if rr == 1
                theta_end_backward{kk} = theta;
            end
        end

        RU_all(rr,:)  = RU;
        RD_all(rr,:)  = RD;
        R2U_all(rr,:) = R2U;
        R2D_all(rr,:) = R2D;

        if rr == 1
            RU_s = movmean(RU, 5);
            dRU  = diff(RU_s);
            [~, idxJump] = max(dRU);

            idxLow  = max(1, idxJump-2);
            idxHigh = min(P.nK, idxJump+2);

            aux.Kjump_guess_low  = Klist(idxLow);
            aux.Kjump_guess_high = Klist(idxHigh);

            theta0_low  = theta_end_forward{idxLow};
            theta0_high = theta_end_backward{idxHigh};

            aux.theta0_low_for_traj  = theta0_low;
            aux.theta0_high_for_traj = theta0_high;

            auxLen = 1400;
            aux.r_low  = short_timeseries_from_theta(P, a, omega, theta0_low,  Klist(idxLow),  auxLen);
            aux.r_high = short_timeseries_from_theta(P, a, omega, theta0_high, Klist(idxHigh), auxLen);

            aux.ts_low  = 1:auxLen;
            aux.ts_high = 1:auxLen;

            aux.theta_low_snapshot  = snapshot_from_theta(P, a, omega, theta0_low,  Klist(idxLow),  80);
            aux.theta_high_snapshot = snapshot_from_theta(P, a, omega, theta0_high, Klist(idxHigh), 80);
        end
    end

    RU  = mean(RU_all, 1);
    RD  = mean(RD_all, 1);
    R2U = mean(R2U_all,1);
    R2D = mean(R2D_all,1);

    A = hysteresis_area_directional(Klist, RU, RD, P);
end

function theta = macro_step_2simplex(theta, omega, a, K2, P)

    theta_local = theta;
    for s = 1:P.microSteps
        Tri = generate_triangles_activity(P.N, a, P.dt, P.mTri);
        theta_local = euler_step_2simplex(theta_local, omega, Tri, K2, P.dt / P.microSteps);
    end
    theta = theta_local;
end

function A = hysteresis_area_directional(Klist, RU, RD, P)

    RU_s = movmean(RU, P.A_smooth_win);
    RD_s = movmean(RD, P.A_smooth_win);
    gap  = max(0, RD_s - RU_s);
    A    = trapz(Klist, gap);
end

function r_ts = short_timeseries_from_theta(P, a, omega, theta0, K2, T)

    theta = theta0;

    warm = 150;
    for t = 1:warm
        theta = macro_step_2simplex(theta, omega, a, K2, P);
    end

    r_ts = zeros(1, T);
    for t = 1:T
        theta = macro_step_2simplex(theta, omega, a, K2, P);
        r_ts(t) = abs(mean(exp(1i*theta)));
    end
end

function theta_snap = snapshot_from_theta(P, a, omega, theta0, K2, warm)

    theta = theta0;
    for t = 1:warm
        theta = macro_step_2simplex(theta, omega, a, K2, P);
    end
    theta_snap = theta;
end

function [Klist, RU, RD] = run_hysteresis_brief(P)

    Klist = linspace(P.Kmin, P.Kmax, P.nK);

    a = activity_rank_powerlaw(P.N, P.a_min, P.gamma);
    omega = P.sigma_w * randn(P.N,1);

    theta = 2*pi*rand(P.N,1);
    RU = zeros(1, P.nK);

    for kk = 1:P.nK
        K2 = Klist(kk);

        for t = 1:P.Ttrans
            theta = macro_step_2simplex(theta, omega, a, K2, P);
        end

        r_sum = 0;
        for t = 1:P.Tmeas
            theta = macro_step_2simplex(theta, omega, a, K2, P);
            r_sum = r_sum + abs(mean(exp(1i*theta)));
        end
        RU(kk) = r_sum / P.Tmeas;
    end

    psi0 = 2*pi*rand();
    theta = mod(psi0 + 0.02*randn(P.N,1), 2*pi);
    for t = 1:(2*P.Ttrans)
        theta = macro_step_2simplex(theta, omega, a, P.Kmax, P);
    end

    RD = zeros(1, P.nK);
    for kk = P.nK:-1:1
        K2 = Klist(kk);

        for t = 1:P.Ttrans
            theta = macro_step_2simplex(theta, omega, a, K2, P);
        end

        r_sum = 0;
        for t = 1:P.Tmeas
            theta = macro_step_2simplex(theta, omega, a, K2, P);
            r_sum = r_sum + abs(mean(exp(1i*theta)));
        end
        RD(kk) = r_sum / P.Tmeas;
    end
end

function stats = collect_temporal_stats(P, a, T)

    M_triangles = zeros(1,T);
    deg2_accum  = zeros(P.N,1);
    deg2_samples = []; %#ok<NASGU>

    sampleEvery = max(1, floor(T/80));
    deg2_hist_pool = [];

    for t = 1:T
        [Tri, deg2] = generate_triangles_activity_with_deg(P.N, a, P.dt, P.mTri);
        M_triangles(t) = size(Tri,2);
        deg2_accum = deg2_accum + deg2;

        if mod(t, sampleEvery)==0
            deg2_hist_pool = [deg2_hist_pool; deg2(:)]; %#ok<AGROW>
        end
    end

    stats = struct();
    stats.M_triangles = M_triangles;
    stats.mean_deg2_by_node = deg2_accum / T;
    stats.deg2_pool = deg2_hist_pool;
end

function theta_snap = get_snapshot_theta(P, a, omega, K2)

    theta = 2*pi*rand(P.N,1);
    warm = max(1200, round(800 / max(P.dt,1e-3)));
    for t = 1:warm
        theta = macro_step_2simplex(theta, omega, a, K2, P);
    end
    for t = 1:300
        theta = macro_step_2simplex(theta, omega, a, K2, P);
    end
    theta_snap = theta;
end

function [ztraj, rtraj] = get_z1_trajectory(P, a, omega, K2, T)

    theta = 2*pi*rand(P.N,1);
    warm = max(1200, round(800 / max(P.dt,1e-3)));
    for t = 1:warm
        theta = macro_step_2simplex(theta, omega, a, K2, P);
    end

    ztraj = zeros(1,T);
    rtraj = zeros(1,T);
    for t = 1:T
        theta = macro_step_2simplex(theta, omega, a, K2, P);
        z = mean(exp(1i*theta));
        ztraj(t) = z;
        rtraj(t) = abs(z);
    end
end

function [ztraj, rtraj] = get_z1_trajectory_from_theta(P, a, omega, theta0, K2, T)

    theta = theta0;
    warm = 120;
    for t = 1:warm
        theta = macro_step_2simplex(theta, omega, a, K2, P);
    end

    ztraj = zeros(1,T);
    rtraj = zeros(1,T);
    for t = 1:T
        theta = macro_step_2simplex(theta, omega, a, K2, P);
        z = mean(exp(1i*theta));
        ztraj(t) = z;
        rtraj(t) = abs(z);
    end
end

function r_ts = short_timeseries(P, a, omega, theta0, K2, T)
    theta = theta0;

    warm = 800;
    for t = 1:warm
        theta = macro_step_2simplex(theta, omega, a, K2, P);
    end

    r_ts = zeros(1, T);
    for t = 1:T
        theta = macro_step_2simplex(theta, omega, a, K2, P);
        r_ts(t) = abs(mean(exp(1i*theta)));
    end
end

function a = activity_rank_powerlaw(N, a_min, gamma)
    i = (1:N)';
    a = a_min * (i / N) .^ (-1/(gamma - 1));
    a(a > 1) = 1;
end

function Tri = generate_triangles_activity(N, a, dt, mTri)
    active = rand(N,1) < (a(:) * dt);
    actIdx = find(active);

    M_est = numel(actIdx) * mTri;
    Tri = zeros(3, M_est);
    cnt = 0;

    for u = 1:numel(actIdx)
        i = actIdx(u);
        for mm = 1:mTri
            j = randi(N);
            while j == i
                j = randi(N);
            end
            k = randi(N);
            while k == i || k == j
                k = randi(N);
            end
            cnt = cnt + 1;
            Tri(:, cnt) = [i; j; k];
        end
    end
    Tri = Tri(:, 1:cnt);
end

function [Tri, deg2] = generate_triangles_activity_with_deg(N, a, dt, mTri)

    active = rand(N,1) < (a(:) * dt);
    actIdx = find(active);

    M_est = numel(actIdx) * mTri;
    Tri = zeros(3, M_est);
    cnt = 0;
    deg2 = zeros(N,1);

    for u = 1:numel(actIdx)
        i = actIdx(u);
        for mm = 1:mTri
            j = randi(N);
            while j == i
                j = randi(N);
            end
            k = randi(N);
            while k == i || k == j
                k = randi(N);
            end
            cnt = cnt + 1;
            Tri(:, cnt) = [i; j; k];

            deg2(i) = deg2(i) + 1;
            deg2(j) = deg2(j) + 1;
            deg2(k) = deg2(k) + 1;
        end
    end
    Tri = Tri(:, 1:cnt);
end

function theta = euler_step_2simplex(theta, omega, Tri, K2, dt)
    N = numel(theta);
    dtheta = omega;

    if ~isempty(Tri)
        deg2 = zeros(N,1);
        S    = zeros(N,1);

        M = size(Tri,2);
        for e = 1:M
            i = Tri(1,e); j = Tri(2,e); k = Tri(3,e);
            ti = theta(i); tj = theta(j); tk = theta(k);

            S(i) = S(i) + sin(tj + tk - 2*ti);
            S(j) = S(j) + sin(ti + tk - 2*tj);
            S(k) = S(k) + sin(ti + tj - 2*tk);

            deg2(i) = deg2(i) + 1;
            deg2(j) = deg2(j) + 1;
            deg2(k) = deg2(k) + 1;
        end

        idx = deg2 > 0;
        dtheta(idx) = dtheta(idx) + K2 * (S(idx) ./ deg2(idx));
    end

    theta = theta + dt * dtheta;
    theta = mod(theta, 2*pi);
end

function [r, r2] = order_parameters(theta)
    z1 = mean(exp(1i*theta));
    z2 = mean(exp(2i*theta));
    r  = abs(z1);
    r2 = abs(z2);
end

function apply_axes_style(figHandle, fontName, fontSize)
    ax = findall(figHandle, 'Type', 'axes');
    for k = 1:numel(ax)
        set(ax(k), 'FontName', fontName, 'FontSize', fontSize);
        set(ax(k), 'LineWidth', 0.9);
    end
end

function mf = meanfield_fixedpoints(alpha_list, sigma_w)


    r_grid = linspace(0,1,2001);
    r_all = [];
    alpha_all = [];
    r_stable = [];
    alpha_stable = [];

    for a = alpha_list
        G = zeros(size(r_grid));
        for i = 1:numel(r_grid)
            r = r_grid(i);
            s = a * r^2;
            if s < 1e-10
                F = 0;
            else
                F = integral(@(w) cos_half_asin(w./s).*gauss_pdf(w, sigma_w), -s, s, ...
                             'RelTol',1e-6,'AbsTol',1e-9);
            end
            G(i) = r - F;
        end

        idx = find(G(1:end-1).*G(2:end) <= 0);
        for k = 1:numel(idx)
            i1 = idx(k); i2 = i1+1;
            r1 = r_grid(i1); r2 = r_grid(i2);
            r_star = bisection_root(@(r) mf_G(r, a, sigma_w), r1, r2, 40);
            r_all(end+1,1) = r_star; %#ok<AGROW>
            alpha_all(end+1,1) = a;  %#ok<AGROW>

            epsr = 1e-4;
            gp = mf_G(min(1,r_star+epsr), a, sigma_w);
            gm = mf_G(max(0,r_star-epsr), a, sigma_w);
            dG = (gp - gm) / (2*epsr);
            if dG > 0
                r_stable(end+1,1) = r_star; %#ok<AGROW>
                alpha_stable(end+1,1) = a;  %#ok<AGROW>
            end
        end
    end

    mf = struct();
    mf.alpha = alpha_all;
    mf.r_all = r_all;
    mf.alpha_stable = alpha_stable;
    mf.r_stable = r_stable;
end

function val = mf_G(r, alpha, sigma_w)

    s = alpha * r^2;
    if s < 1e-10
        F = 0;
    else
        F = integral(@(w) cos_half_asin(w./s).*gauss_pdf(w, sigma_w), -s, s, ...
                     'RelTol',1e-6,'AbsTol',1e-9);
    end
    val = r - F;
end

function y = cos_half_asin(x)

    x = max(-1, min(1, x));
    y = sqrt((1 + sqrt(1 - x.^2))/2);
end

function y = gauss_pdf(w, sigma)
    y = exp(-(w.^2)/(2*sigma^2)) / (sqrt(2*pi)*sigma);
end

function r = bisection_root(fun, a, b, iters)

    fa = fun(a); fb = fun(b);
    if fa == 0, r = a; return; end
    if fb == 0, r = b; return; end
    lo = a; hi = b;
    for k = 1:iters
        mid = 0.5*(lo+hi);
        fm = fun(mid);
        if fa*fm <= 0
            hi = mid; fb = fm;
        else
            lo = mid; fa = fm;
        end
    end
    r = 0.5*(lo+hi);
end