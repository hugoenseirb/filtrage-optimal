clear; close all; clc;
addpath('donnees');   % pour mesures, trajectoire et resampling.m

%% Parametres
N   = 1000;          % nombre de particules
T   = 1;             % periode d'echantillonnage (s)
su  = 2;             % ecart-type bruit d'etat (m/s^2)
sr  = 50;            % ecart-type bruit de distance (m)
sth = pi/100;        % ecart-type bruit d'angle (rad)
su2 = su^2; sr2 = sr^2; sth2 = sth^2;

%% Donnees
load('mesures_radar.mat');        % Z     : 2 x K  [r; theta]
load('trajectoire_reelle.mat');   % Xvrai : 4 x K  [x; vx; y; vy]
K = size(Z, 2);

%% Matrices d'etat
[Phi, G] = matrices_etat(T);

%% Initialisation : toutes les particules = vrai etat a t=1
X = repmat(Xvrai(:,1), 1, N);   % 4 x N
w = ones(1, N) / N;             % vecteur ligne
xest = zeros(4, K);
xest(:,1) = Xvrai(:,1);

%% Filtre particulaire SIR
for k = 2:K
    rm  = Z(1,k);
    thm = Z(2,k);

    for i = 1:N
        X(:,i) = fonction_simu_modele_etat(X(:,i), Phi, G, su2);           % prediction
        w(i)   = w(i) * fonction_vraisemblance(X(:,i), rm, thm, sr2, sth2); % ponderation
    end

    w = w / sum(w);

    xest(:,k) = X * w';              % estimation (moyenne ponderee)

    [X, w] = resampling(X, w);       % reechantillonnage
end

%% Resultats
err  = sqrt((xest(1,:)-Xvrai(1,:)).^2 + (xest(3,:)-Xvrai(3,:)).^2);
rmse = sqrt(mean(err.^2));
fprintf('RMSE position = %.1f m\n', rmse);

xm = Z(1,:) .* cos(Z(2,:));     % mesures en cartesien (affichage)
ym = Z(1,:) .* sin(Z(2,:));

figure;
plot(Xvrai(1,:), Xvrai(3,:), 'g-', 'LineWidth', 2); hold on;
plot(xest(1,:), xest(3,:), 'r--', 'LineWidth', 2);
plot(xm, ym, 'k.', 'MarkerSize', 6);
legend('Vraie trajectoire', 'Estimation SIR', 'Mesures');
xlabel('x (m)'); ylabel('y (m)'); grid on; axis equal;
title(sprintf('Filtre particulaire SIR, N = %d', N));

figure;
plot(1:K, err, 'LineWidth', 1.5); grid on;
xlabel('k'); ylabel('Erreur de position (m)');
title(sprintf('Erreur d''estimation (RMSE = %.1f m)', rmse));