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

%% ===== 3) Influence de l'initialisation (N = N_aff, M runs) =====
dlist = [0 50 100 200 500 1000 2000];   % decalage de la position initiale (m)
nd = length(dlist);
eqm_k_ponct = zeros(nd, K);             % EQM(k) moyenne, nuage ponctuel
eqm_ponct   = zeros(M, nd);             % EQM globale par run, nuage ponctuel
eqm_etale   = zeros(M, nd);             % EQM globale par run, nuage etale

for a = 1:nd
    d  = dlist(a);
    x0 = Xvrai(:,1) + [d/sqrt(2); 0; d/sqrt(2); 0];   % position decalee de d, vitesse vraie
    sig0 = [d/sqrt(2); 0; d/sqrt(2); 0];              % dispersion du nuage etale
    e2k = zeros(M, K);
    for j = 1:M
        % nuage ponctuel
        xe = filtre_sir(Z, x0, N_aff, P);
        e2 = (xe(1,:)-Xvrai(1,:)).^2 + (xe(3,:)-Xvrai(3,:)).^2;
        e2k(j,:) = e2;
        eqm_ponct(j,a) = sqrt(mean(e2));
        % nuage etale
        xe = filtre_sir(Z, x0, N_aff, P, sig0);
        e2 = (xe(1,:)-Xvrai(1,:)).^2 + (xe(3,:)-Xvrai(3,:)).^2;
        eqm_etale(j,a) = sqrt(mean(e2));
    end
    eqm_k_ponct(a,:) = sqrt(mean(e2k, 1));
    fprintf('d = %4d m : EQM ponctuel = %7.1f m, EQM etale = %7.1f m\n', ...
            d, mean(eqm_ponct(:,a)), mean(eqm_etale(:,a)));
end

% Figure 4 : influence de l'initialisation
couleurs = turbo(nd);
figure('Position', [100 100 1200 450]);

% gauche : EQM(k) pour chaque decalage (nuage ponctuel)
subplot(1,2,1); hold on;
for a = 1:nd
    semilogy(1:K, eqm_k_ponct(a,:), 'LineWidth', 1.5, 'Color', couleurs(a,:));
end
set(gca, 'YScale', 'log'); grid on;
xlabel('k'); ylabel('EQM position (m)');
legend(arrayfun(@(d) sprintf('d = %d m', d), dlist, 'UniformOutput', false), ...
       'Location', 'northeast');
title(sprintf('EQM(k), nuage initial ponctuel (N = %d)', N_aff));

% droite : EQM globale vs decalage, ponctuel vs etale
subplot(1,2,2); hold on;
errorbar(1:nd, mean(eqm_ponct,1), std(eqm_ponct,0,1), 'o-', 'LineWidth', 2);
errorbar(1:nd, mean(eqm_etale,1), std(eqm_etale,0,1), 's-', 'LineWidth', 2);
set(gca, 'YScale', 'log'); grid on;
xticks(1:nd); xticklabels(string(dlist));
xlabel('Decalage initial d (m)'); ylabel('EQM sur toute la trajectoire (m)');
legend('Nuage ponctuel', 'Nuage etale (\sigma_0 = d)', 'Location', 'northwest');
title(sprintf('EQM globale vs decalage (%d runs)', M));

saveas(gcf, 'fig4_init.png');

%% ===================================================
%% Filtre particulaire SIR (vectorise)
function [xest, neff_moy] = filtre_sir(Z, x0, N, P, sig0)
    if nargin < 5, sig0 = zeros(4,1); end   % par defaut : nuage ponctuel
    K = size(Z, 2);
    X = x0 + sig0 .* randn(4, N);           % particules initiales
    w = ones(1, N) / N;
    xest = zeros(4, K);
    xest(:,1) = X * w';
    neff = zeros(1, K-1);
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
        neff(k-1) = 1 / sum(w.^2);          % taille effective avant reechantillonnage
        % estimation
        xest(:,k) = X * w';
        % reechantillonnage
        [X, w] = resampling(X, w);
    end
    neff_moy = mean(neff);
end
%% ===== 4) Sensibilite aux bruits (N = N_aff, init exacte, M runs) =====
Mb = 10;
x0 = Xvrai(:,1);
S0 = load('mesures_radar_non_bruitees.mat');  Zvrai = S0.Z;   % vraies (r, theta)

% --- 4a) bruit d'etat su dans le filtre (mesures d'origine) ---
su_list = [0.1 0.5 1 2 5 10 20];
eqm_su = zeros(Mb, length(su_list));
for a = 1:length(su_list)
    Pa = P;  Pa.su2 = su_list(a)^2;
    for j = 1:Mb
        xe = filtre_sir(Z, x0, N_aff, Pa);
        eqm_su(j,a) = sqrt(mean((xe(1,:)-Xvrai(1,:)).^2 + (xe(3,:)-Xvrai(3,:)).^2));
    end
    fprintf('su = %5.1f : EQM = %7.1f m\n', su_list(a), mean(eqm_su(:,a)));
end

% --- 4b) niveau du bruit de mesure (filtre adapte au vrai bruit) ---
s_list = [0.01 0.03 0.1 0.3 1 2 4];          % facteur sur (sr, sth)
eqm_s = zeros(Mb, length(s_list));  neff_s = zeros(Mb, length(s_list));
for a = 1:length(s_list)
    Pa = P;  Pa.sr2 = (s_list(a)*sr)^2;  Pa.sth2 = (s_list(a)*sth)^2;
    for j = 1:Mb
        Zb = Zvrai + [s_list(a)*sr*randn(1,K); s_list(a)*sth*randn(1,K)];
        [xe, neff_s(j,a)] = filtre_sir(Zb, x0, N_aff, Pa);
        eqm_s(j,a) = sqrt(mean((xe(1,:)-Xvrai(1,:)).^2 + (xe(3,:)-Xvrai(3,:)).^2));
    end
    fprintf('s = %5.2f (sr = %6.1f m) : EQM = %7.1f m, Neff moyen = %6.1f\n', ...
            s_list(a), s_list(a)*sr, mean(eqm_s(:,a)), mean(neff_s(:,a)));
end

% --- 4c) sigma de mesure du filtre != vrai sigma (mesures d'origine) ---
c_list = [0.1 0.25 0.5 1 2 4 8];             % facteur sur (sr, sth) du filtre
eqm_c = zeros(Mb, length(c_list));  neff_c = zeros(Mb, length(c_list));
for a = 1:length(c_list)
    Pa = P;  Pa.sr2 = (c_list(a)*sr)^2;  Pa.sth2 = (c_list(a)*sth)^2;
    for j = 1:Mb
        [xe, neff_c(j,a)] = filtre_sir(Z, x0, N_aff, Pa);
        eqm_c(j,a) = sqrt(mean((xe(1,:)-Xvrai(1,:)).^2 + (xe(3,:)-Xvrai(3,:)).^2));
    end
    fprintf('c = %5.2f : EQM = %7.1f m, Neff moyen = %6.1f\n', ...
            c_list(a), mean(eqm_c(:,a)), mean(neff_c(:,a)));
end

% --- Figure 5 ---
figure('Position', [100 100 1500 420]);

subplot(1,3,1);
errorbar(su_list, mean(eqm_su), std(eqm_su), 'o-', 'LineWidth', 2);
set(gca, 'XScale', 'log', 'YScale', 'log'); grid on;
xlabel('\sigma_u du filtre (m/s^2)'); ylabel('EQM (m)');
title('(a) Bruit d''etat');

subplot(1,3,2);
yyaxis left;
errorbar(s_list*sr, mean(eqm_s), std(eqm_s), 'o-', 'LineWidth', 2);
set(gca, 'YScale', 'log'); ylabel('EQM (m)');
yyaxis right;
plot(s_list*sr, mean(neff_s), 's--', 'LineWidth', 1.5);
set(gca, 'YScale', 'log'); ylabel('N_{eff} moyen');
set(gca, 'XScale', 'log'); grid on;
xlabel('\sigma_r vrai = \sigma_r filtre (m)   [\sigma_\theta proportionnel]');
title('(b) Niveau du bruit de mesure');

subplot(1,3,3);
yyaxis left;
errorbar(c_list, mean(eqm_c), std(eqm_c), 'o-', 'LineWidth', 2);
set(gca, 'YScale', 'log'); ylabel('EQM (m)');
yyaxis right;
plot(c_list, mean(neff_c), 's--', 'LineWidth', 1.5);
set(gca, 'YScale', 'log'); ylabel('N_{eff} moyen');
set(gca, 'XScale', 'log'); grid on;
xlabel('c = \sigma_{filtre} / \sigma_{vrai}');
title('(c) Bruit de mesure mal specifie');

saveas(gcf, 'fig5_bruits.png');