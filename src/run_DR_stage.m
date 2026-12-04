function dr = run_DR_stage(prob, cfg, ofm, log)
%RUN_DR_STAGE  Dimensional-reduction multi-start (seed for JOINT).  DOF = m-4; never reported.
%  Body moved verbatim from retrieve_charges_standalone.m (behaviour unchanged).

%% Unpack
Lightning_Type = cfg.Lightning_Type;
Log_Fmincon_Exits = cfg.Log_Fmincon_Exits;
N_z_hi = cfg.N_z_hi;
N_z_lo = cfg.N_z_lo;
P_z_hi = cfg.P_z_hi;
P_z_lo = cfg.P_z_lo;
Q_max = cfg.Q_max;
Cartesian_Mills = prob.Cartesian_Mills;
Network_Matrix = prob.Network_Matrix;
Test_E_Values = prob.Test_E_Values;
m = prob.m;
n_params = prob.n_params;
sigma = prob.sigma;
x_hi_net = prob.x_hi_net;
x_lo_net = prob.x_lo_net;
y_hi_net = prob.y_hi_net;
y_lo_net = prob.y_lo_net;
ofm1_valid = ofm.ofm1_valid;
q_sol_vec_1 = ofm.q_sol_vec_1;

%% =========================================================================
%  STAGE 3: DIMENSIONAL REDUCTION (DR) MULTI-START
%% =========================================================================
if strcmpi(Lightning_Type, 'CG')
    lb_DR=[-Q_max,x_lo_net,y_lo_net,N_z_lo]; ub_DR=[0,x_hi_net,y_hi_net,N_z_hi];
else
    lb_DR=[0,x_lo_net,y_lo_net,N_z_lo]; ub_DR=[Q_max,x_hi_net,y_hi_net,N_z_hi];
end

Chi_sq_DR=@(p) DR_chi_square(p,Test_E_Values,Cartesian_Mills,Network_Matrix,...
    sigma,m,n_params,x_lo_net,x_hi_net,y_lo_net,y_hi_net,P_z_lo,P_z_hi,Q_max);

opt_DR=optimoptions('fmincon','Display','off','Algorithm','sqp',...
    'TolFun',1e-10,'TolX',1e-10,'MaxIterations',5000,'MaxFunctionEvaluations',50000);

ms_x=linspace(x_lo_net,x_hi_net,5); ms_y=linspace(y_lo_net,y_hi_net,5);
ms_z=linspace(N_z_lo,N_z_hi,7);
% Positive ms_q are clipped to 0 by lb_DR for CG (gives a useful spatial seed
% near the dominant P location when |Q_P|>|Q_N|); OFM Stage 1 seeds the other regime.
ms_q=[5,10,15,30];
candidates=[]; candidate_chi=[];
for xi=1:5;for yi=1:5;for zi=1:7;for qi=1:4
    c=[ms_q(qi),ms_x(xi),ms_y(yi),ms_z(zi)];
    candidates=[candidates;c]; candidate_chi=[candidate_chi;Chi_sq_DR(c)]; %#ok<AGROW>
end;end;end;end
if ofm1_valid
    candidates=[candidates;q_sol_vec_1]; candidate_chi=[candidate_chi;Chi_sq_DR(q_sol_vec_1)];
end
[~,si]=sort(candidate_chi,'ascend'); top_starts=candidates(si(1:min(10,end)),:);

best_chi_DR=inf; DR_params_1=[NaN,NaN,NaN,NaN]; DR_params_2=[NaN,NaN,NaN,NaN];
n_dr = size(top_starts,1);  dr_ef = nan(n_dr,1);  dr_best_k = 0;
if Log_Fmincon_Exits
    log('  --- fmincon exits: DR stage (%d starts, SQP, MaxIter=%d, MaxFunEval=%d) ---\n', ...
        n_dr, opt_DR.MaxIterations, opt_DR.MaxFunctionEvaluations);
end
for k=1:n_dr
    p0=max(top_starts(k,:),lb_DR); p0=min(p0,ub_DR);
    try
        [p1,ct,ef_dr,out_dr]=fmincon(Chi_sq_DR,p0,[],[],[],[],lb_DR,ub_DR,[],opt_DR);
        dr_ef(k) = ef_dr;
        [p2,pinfo]=polish_P_region(p1,Test_E_Values,Cartesian_Mills,...
                           x_lo_net,x_hi_net,y_lo_net,y_hi_net,P_z_lo,P_z_hi,Q_max);
        if ~any(isnan(p2))
            cp=compute_chi_square(EFM_E_Values_2_charges(p1,p2,Cartesian_Mills),...
                                  Test_E_Values,sigma,m,n_params);
        else; cp=ct; end
        if cp<best_chi_DR; best_chi_DR=cp; DR_params_1=p1; DR_params_2=p2; dr_best_k=k; end
        if Log_Fmincon_Exits
            log_fmincon_exit(log, 'DR', k, n_dr, p0([1 4]), p1([1 4]), ct, ef_dr, out_dr, ...
                             opt_DR.MaxIterations, opt_DR.MaxFunctionEvaluations, ...
                             sprintf('Q_N %+.3f->%+.3f C | z_N %.0f->%.0f m | DR+polish chi2=%.4f%s', ...
                                     p0(1), p1(1), p0(4), p1(4), cp, ternary_str(dr_best_k==k,'  <- best so far','')));
            log_fmincon_exit(log, 'DR polish P', k, n_dr, [NaN NaN], p2([1 4]), NaN, pinfo.exitflag, pinfo.output, ...
                             pinfo.maxit, pinfo.maxfe, sprintf('Q_P %+.3f C | z_P %.0f m%s', p2(1), p2(4), pinfo.err));
        end
    catch ME
        if Log_Fmincon_Exits
            log('    [DR %2d/%2d] ERROR (start skipped): %s\n', k, n_dr, ME.message);
        end
    end
end
if Log_Fmincon_Exits
    log('  DR exit summary: %s\n', fmincon_exit_summary(dr_ef));
end
log('  DR chi2=%.6f (m=%d, DOF=%d)\n', best_chi_DR, m, m-n_params);


%% Pack
dr.DR_params_1 = DR_params_1;
dr.DR_params_2 = DR_params_2;
dr.best_chi_DR = best_chi_DR;
end
