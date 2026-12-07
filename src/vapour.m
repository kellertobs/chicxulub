function [Vq] = vapour(T,C,Plith)

Tv    = 100 + 275/2.15e7 .* Plith;
Vqmax = (0.25-C)./(0.25-0);              % maximum 0.25 salinity in brine
Vq    = min(Vqmax,1./(1+exp(-(T-Tv)./max(4,C.*500)))); 

end