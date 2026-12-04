function chi=DR_chi_square(p,E,CM,NM,sigma,m,n,xl,xh,yl,yh,Pzl,Pzh,Qm)
%DR_CHI_SQUARE  DR objective: chi-square of N source p plus the P source eliminated by an OFM (or linear-LS fallback) residual solve.
    [p2,v]=OFM_residual_solver(p,E,CM,NM,xl,xh,yl,yh,Pzl,Pzh,Qm);
    if ~v; p2=fast_linear_ls(p,E,CM,xl,xh,yl,yh,Pzl,Pzh,Qm); end
    if any(isnan(p2)); chi=1e12; return; end
    chi=compute_chi_square(EFM_E_Values_2_charges(p,p2,CM),E,sigma,m,n);
end
