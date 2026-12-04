function p2=fast_linear_ls(p1,E,CM,xl,xh,yl,yh,Pzl,Pzh,Qm)
%FAST_LINEAR_LS  Fallback P-source solve: 6^3 grid with closed-form linear LS for the charge.
    e_0=8.854e-12; c=2*pi*e_0;
    Er=E-EFM_E_Values_1_charge(p1,CM);
    ng=6; xg=linspace(xl,xh,ng); yg=linspace(yl,yh,ng); zg=linspace(Pzl,Pzh,ng);
    bn=inf; p2=[NaN,NaN,NaN,NaN];
    for xi=1:ng;for yi=1:ng;for zi=1:ng
        xp=xg(xi);yp=yg(yi);zp=zg(zi);
        dx=CM(:,1)-xp;dy=CM(:,2)-yp;R2=dx.^2+dy.^2+zp^2;k=-zp./(c*R2.^(3/2));
        qp=(k'*Er)/(k'*k);
        if abs(qp)<=Qm; r=norm(k*qp-Er); if r<bn; bn=r; p2=[qp,xp,yp,zp]; end; end
    end;end;end
end
