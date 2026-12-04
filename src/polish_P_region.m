function [params_2,pinfo]=polish_P_region(params_1,E,CM,x_lo,x_hi,y_lo,y_hi,Pzl,Pzh,Qm)
%POLISH_P_REGION  DR polish: grid-seeded fmincon fit of the P source to the residual after removing the N source.
    e_0=8.854e-12; c=2*pi*e_0;
    Eq1=EFM_E_Values_1_charge(params_1,CM); Er=E-Eq1;
    CP=@(p)sum((EFM_E_Values_1_charge(p,CM)-Er).^2);
    lb=[-Qm,x_lo,y_lo,Pzl]; ub=[Qm,x_hi,y_hi,Pzh];
    ng=10; xg=linspace(x_lo,x_hi,ng); yg=linspace(y_lo,y_hi,ng); zg=linspace(Pzl,Pzh,ng);
    bs=inf; sd=[0,mean([x_lo x_hi]),mean([y_lo y_hi]),mean([Pzl Pzh])];
    for xi=1:ng;for yi=1:ng;for zi=1:ng
        xp=xg(xi);yp=yg(yi);zp=zg(zi);
        dx=CM(:,1)-xp; dy=CM(:,2)-yp; R2=dx.^2+dy.^2+zp^2; k=-zp./(c*R2.^(3/2));
        qp=(k'*Er)/(k'*k);
        if abs(qp)<=Qm; cv=CP([qp,xp,yp,zp]); if cv<bs; bs=cv; sd=[qp,xp,yp,zp]; end; end
    end;end;end
    sd=max(sd,lb); sd=min(sd,ub);
    op=optimoptions('fmincon','Display','off','Algorithm','sqp','TolFun',1e-10,'TolX',1e-10,...
        'MaxIterations',2000,'MaxFunctionEvaluations',20000);
    pinfo = struct('exitflag',NaN,'output',[],'maxit',op.MaxIterations,'maxfe',op.MaxFunctionEvaluations,'err','');
    try
        [params_2,~,pinfo.exitflag,pinfo.output]=fmincon(CP,sd,[],[],[],[],lb,ub,[],op);
    catch ME
        params_2=sd; pinfo.err=[' | ERROR, grid seed returned: ' ME.message];
    end
end
