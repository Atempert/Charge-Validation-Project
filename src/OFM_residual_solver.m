function [p2,v]=OFM_residual_solver(p1,E,CM,NM,xl,xh,yl,yh,Pzl,Pzh)
%OFM_RESIDUAL_SOLVER  OFM solve of the P source on the residual dE - field(N source).
    e_0=8.854e-12; c=2*pi*e_0; v=false; p2=[NaN,NaN,NaN,NaN];
    Er=E-EFM_E_Values_1_charge(p1,CM);
    for a=1:100
        if a==1; Ew=Er; else; Ew=Er.*(1+0.06*randn(size(Er))); end
        if any(Ew==0)||any(~isfinite(Ew)); continue; end
        if any(Ew>0)&&any(Ew<0); continue; end
        d=abs(Ew).^(-2/3); s=NM*d;
        s1=s(1);s2=s(2);s3=s(3);s4=s(4); disc=s1*s4-s2^2-s3^2;
        if disc<=0||s1==0; continue; end
        xp=s2/s1;yp=s3/s1;zp=sqrt(disc)/s1;
        qp=(c*Ew(1))/(sqrt(s1^2*s4-s1*s2^2-s1*s3^2)*abs(Ew(1)));
        if xp>=xl&&xp<=xh&&yp>=yl&&yp<=yh&&zp>=Pzl&&zp<=Pzh&&abs(qp)>0&&abs(qp)<=100
            p2=[qp,xp,yp,zp]; v=true; return
        end
    end
end
