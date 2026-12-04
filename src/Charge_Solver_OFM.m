function [qv,valid,na,dg]=Charge_Solver_OFM(E,NM,region,xl,xh,yl,yh,zl,zh,lt,Qm)
%CHARGE_SOLVER_OFM  OFM analytic single-monopole solve (attempt 1 as-is, attempts 2-100 with 6% noise); first in-box solution wins.
    % OFM (Koshak et al. 2007, Eqs. 17-20).  Attempt 1 uses the data as-is;
    % attempts 2-100 add 6% multiplicative noise.  First attempt that lands
    % inside the acceptance box (domain, |Q|<=Qm, CG/IC sign) is returned.  Qm = Q_max (C).
    e_0=eps0(); c=2*pi*e_0;
    if strcmpi(lt, 'CG')
        if strcmp(region,'N_region'); sc=@(q)q<0; else; sc=@(q)q>0; end
    else
        if strcmp(region,'N_region'); sc=@(q)q>0; else; sc=@(~)true; end
    end
    valid=false; na=0; qv=[NaN,NaN,NaN,NaN];
    dg = struct('a1',[NaN NaN NaN NaN],'n_zero',0,'n_mixed',0,'n_disc',0, ...
                'n_xy',0,'n_z',0,'n_qmag',0,'n_qsign',0,'zr',[NaN NaN],'qr',[NaN NaN],'n_solved',0);
    zs=[]; qs=[];
    for a=1:100
        na=a;
        if a==1; Ew=E; else; Ew=E.*(1+0.06*randn(size(E))); end
        if any(Ew==0)||any(~isfinite(Ew)); dg.n_zero=dg.n_zero+1; continue; end
        if any(Ew>0)&&any(Ew<0); dg.n_mixed=dg.n_mixed+1; continue; end
        d=abs(Ew).^(-2/3); s=NM*d;
        s1=s(1);s2=s(2);s3=s(3);s4=s(4); disc=s1*s4-s2^2-s3^2;
        if disc<=0||s1==0; dg.n_disc=dg.n_disc+1; continue; end
        x=s2/s1;y=s3/s1;z=sqrt(disc)/s1;
        q=(c*Ew(1))/(sqrt(s1^2*s4-s1*s2^2-s1*s3^2)*abs(Ew(1)));
        dg.n_solved=dg.n_solved+1; zs(end+1)=z; qs(end+1)=q; %#ok<AGROW>
        if a==1; dg.a1=[q x y z]; end
        if x>=xl&&x<=xh&&y>=yl&&y<=yh&&z>=zl&&z<=zh&&abs(q)>0&&abs(q)<=Qm&&sc(q)
            qv=[q,x,y,z]; valid=true; return
        end
        if ~(x>=xl&&x<=xh&&y>=yl&&y<=yh); dg.n_xy=dg.n_xy+1; end
        if ~(z>=zl&&z<=zh);               dg.n_z=dg.n_z+1;  end
        if ~(abs(q)>0&&abs(q)<=Qm);      dg.n_qmag=dg.n_qmag+1; end
        if ~sc(q);                        dg.n_qsign=dg.n_qsign+1; end
    end
    if ~isempty(zs); dg.zr=[min(zs) max(zs)]; dg.qr=[min(qs) max(qs)]; end
end
