function [Xr,wr]=resampling(X,w)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  Entrées
%  X : tableau contenant les particules à rééchantillonner
%  X(:,k) est un vecteur colonne correspondant à la kième particule
%  w : vecteur contenant les poids associés aux particules
%  w(k) : poids de la kième particule
%  Sorties
%  Xr : tableau contenant les particules après rééchantillonnage
%  X(:,k) est un vecteur colonne correspondant à la kième particule
%  wr : vecteur contenant les particules après rééchantillonnage
%  wr(k) : poids de la kième particule

N1=size(X,2);
N2=N1;

ind_select = zeros(1,N2);

% sample the particles 

u=zeros(1,N2);
N_sons=zeros(1,N1);
dist=cumsum(w);

aux=rand(1);
u=aux:1:(N2-1+aux);
u=u./N2;

j=1;
for i=1:N2
   while (u(1,i)>=dist(1,j))
      j=j+1;
   end
   N_sons(1,j)=N_sons(1,j)+1;
end

ind=1;

for i=1:N1,
   
   % if copy then keep it here
   if (N_sons(1,i)>0)
       
      for j=ind:ind+N_sons(1,i)-1
         ind_select(j) = i;
      end
      
   end
   
   ind=ind+N_sons(1,i);
   
end

Xr = X(:,ind_select);
wr = ones(1,N2)/N2;
