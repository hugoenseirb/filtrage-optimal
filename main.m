clear; close all; clc;
addpath('donnees');   % pour mesures, trajectoire et resampling.m

%% Parametres
T   = 1;             % periode d'echantillonnage (s)
su  = 2;             % ecart-type bruit d'etat (m/s^2)
sr  = 50;            % ecart-type bruit de distance (m)
sth = pi/100;        % ecart-type bruit d'angle (rad)
P.su2 = su^2; P.sr2 = sr^2; P.sth2 = sth^2;

N_aff = 1000;                              % N pour les figures trajectoire / erreur
Nlist = unique(round(logspace(1, 4.5, 25)));   % 25 valeurs de N entre 10 et ~31600
M     = 10;                                % nb de runs Monte-Carlo par N

%% Donnees
load('mesures_radar.mat');        % Z     : 2 x K  [r; theta]
load('trajectoire_reelle.mat');   % Xvrai : 4 x K  [x; vx; y; vy]
K = size(Z, 2);

%% Matrices d'etat
[P.Phi, P.G] = matrices_etat(T);

%% ===== 1) Un seul run pour N = N_aff =====
xest = filtre_sir(Z, Xvrai(:,1), N_aff, P);
err  = sqrt((xest(1,:)-Xvrai(1,:)).^2 + (xest(3,:)-Xvrai(3,:)).^2);
rmse = sqrt(mean(err.^2));
fprintf('N = %d : RMSE = %.1f m\n', N_aff, rmse);

xm = Z(1,:) .* cos(Z(2,:));     % mesures en cartesien (affichage)
ym = Z(1,:) .* sin(Z(2,:));

% Figure 1 : trajectoire
figure; hold on;
plot(xm, ym, '.', 'Color', [0.6 0.6 0.6], 'MarkerSize', 5);
plot(Xvrai(1,:), Xvrai(3,:), 'w-', 'LineWidth', 2.5);
plot(xest(1,:), xest(3,:), 'r--', 'LineWidth', 2);
legend('Mesures', 'Vraie trajectoire', 'Estimation SIR', 'Location', 'best');
xlabel('x (m)'); ylabel('y (m)'); grid on; axis equal;
title(sprintf('Filtre particulaire SIR, N = %d', N_aff));
saveas(gcf, 'fig1_trajectoire.png');

% Figure 2 : erreur au cours du temps
figure;
plot(1:K, err, 'LineWidth', 1.5); grid on;
xlabel('k'); ylabel('Erreur de position (m)');
title(sprintf('Erreur d''estimation, N = %d (RMSE = %.1f m)', N_aff, rmse));
saveas(gcf, 'fig2_erreur.png');

%% ===== 2) EQM globale en fonction de N (moyenne sur M runs) =====
nN = length(Nlist);
rmse_runs = zeros(M, nN);
tps = zeros(1, nN);

for a = 1:nN
    tic;
    for j = 1:M
        xe = filtre_sir(Z, Xvrai(:,1), Nlist(a), P);
        e2 = (xe(1,:)-Xvrai(1,:)).^2 + (xe(3,:)-Xvrai(3,:)).^2;
        rmse_runs(j,a) = sqrt(mean(e2));
    end
    tps(a) = toc / M;
    fprintf('N = %6d : EQM moyenne = %7.1f m (%.2f s/run)\n', ...
            Nlist(a), mean(rmse_runs(:,a)), tps(a));
end

rmse_moy = mean(rmse_runs, 1);
rmse_std = std(rmse_runs, 0, 1);

% Figure 3 : EQM vs N
figure; hold on;
fill([Nlist, fliplr(Nlist)], ...
     [rmse_moy - rmse_std, fliplr(rmse_moy + rmse_std)], ...
     [0.3 0.6 1], 'FaceAlpha', 0.25, 'EdgeColor', 'none');
plot(Nlist, rmse_moy, 'o-', 'LineWidth', 2, 'MarkerSize', 5, 'Color', [0.2 0.5 1]);
set(gca, 'XScale', 'log');
grid on;
xlabel('Nombre de particules N (echelle log)');
ylabel('EQM sur toute la trajectoire (m)');
legend(sprintf('\\pm 1 ecart-type (%d runs)', M), 'EQM moyenne', 'Location', 'northeast');
title('EQM globale en fonction du nombre de particules');
saveas(gcf, 'fig3_eqm_vs_N.png');

%% ===================================================
%% Filtre particulaire SIR (vectorise)
function xest = filtre_sir(Z, x0, N, P)
    K = size(Z, 2);
    X = repmat(x0, 1, N);          % toutes les particules = vrai etat a t=1
    w = ones(1, N) / N;
    xest = zeros(4, K);
    xest(:,1) = x0;
    for k = 2:K
        % prediction
        X = P.Phi * X + P.G * sqrt(P.su2) * randn(2, N);
        % ponderation
        r   = fonction_r(X(1,:), X(3,:));
        th  = fonction_theta(X(1,:), X(3,:));
        dth = atan2(sin(Z(2,k) - th), cos(Z(2,k) - th));
        w = w .* exp(-(Z(1,k) - r).^2 / (2*P.sr2) - dth.^2 / (2*P.sth2));
        if sum(w) == 0
            w = ones(1, N) / N;
        end
        w = w / sum(w);
        % estimation
        xest(:,k) = X * w';
        % reechantillonnage
        [X, w] = resampling(X, w);
    end
end