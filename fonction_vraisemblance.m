function L = vraisemblance(x, rm, thm, sr2, sth2)
    r  = fonction_r(x(1), x(3));
    th = fonction_theta(x(1), x(3));
    L = 1/(2*pi*sqrt(sr2*sth2)) * exp(-(rm-r)^2/(2*sr2) - (thm-th)^2/(2*sth2));
end