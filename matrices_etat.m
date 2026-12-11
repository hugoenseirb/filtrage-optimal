function [Phi, G] = matrices_etat(T)

Phi = [1 T 0 0 ;
       0 1 0 0 ;
       0 0 1 T ;
       0 0 0 1];

G   = [T^2/2   0   ;
       T       0   ;
       0     T^2/2 ;
       0       T   ];
end
