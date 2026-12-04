function chi=compute_chi_square(Em,Eo,sigma,m,n)
%COMPUTE_CHI_SQUARE  Reduced chi-square, Koshak (2007) Eq. 1: sum(((Em-Eo)./sigma).^2)/(m-n).
    resid = (Em - Eo) ./ sigma;
    chi   = sum(resid.^2) / (m - n);
end
