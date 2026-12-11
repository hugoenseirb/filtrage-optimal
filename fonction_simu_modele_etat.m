function x = simu_modele_etat(x_prec, Phi, G, su2)
    u = sqrt(su2) * randn(2,1);
    x = Phi * x_prec + G * u;
end