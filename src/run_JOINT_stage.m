function jt = run_JOINT_stage(prob, cfg, dr, log)
%RUN_JOINT_STAGE  8-parameter constrained refinement: the reported solution (chi2 DOF = m-8).
%  Body moved verbatim from retrieve_charges_standalone.m.

%% Unpack
JOINT_Extra_Starts_N = cfg.JOINT_Extra_Starts_N;
JOINT_Extra_Starts_Seed = cfg.JOINT_Extra_Starts_Seed;
Lightning_Type = cfg.Lightning_Type;
Log_Fmincon_Exits = cfg.Log_Fmincon_Exits;
Min_z_separation = cfg.Min_z_separation;
N_z_hi = cfg.N_z_hi;
N_z_lo = cfg.N_z_lo;
P_z_hi = cfg.P_z_hi;
P_z_lo = cfg.P_z_lo;
Q_max = cfg.Q_max;
Q_ratio_max = cfg.Q_ratio_max;
Cartesian_Mills = prob.Cartesian_Mills;
Test_E_Values = prob.Test_E_Values;
m = prob.m;
n_params = prob.n_params;
sigma = prob.sigma;
x_hi_jN = prob.x_hi_jN;
x_hi_jP = prob.x_hi_jP;
x_lo_jN = prob.x_lo_jN;
x_lo_jP = prob.x_lo_jP;
y_hi_jN = prob.y_hi_jN;
y_hi_jP = prob.y_hi_jP;
y_lo_jN = prob.y_lo_jN;
y_lo_jP = prob.y_lo_jP;
DR_params_1 = dr.DR_params_1;
DR_params_2 = dr.DR_params_2;

%% =========================================================================
%  STAGE 4: JOINT 8-PARAMETER CONSTRAINED REFINEMENT  (the reported solution)
%% =========================================================================
if strcmpi(Lightning_Type, 'CG')
    lb_j=[-Q_max,x_lo_jN,y_lo_jN,N_z_lo, 0,     x_lo_jP,y_lo_jP,P_z_lo];
    ub_j=[0,     x_hi_jN,y_hi_jN,N_z_hi, Q_max, x_hi_jP,y_hi_jP,P_z_hi];
else
    lb_j=[0,     x_lo_jN,y_lo_jN,N_z_lo,-Q_max,x_lo_jP,y_lo_jP,P_z_lo];
    ub_j=[Q_max, x_hi_jN,y_hi_jN,N_z_hi, Q_max,x_hi_jP,y_hi_jP,P_z_hi];
end
Csj=@(p) compute_chi_square(EFM_E_Values_2_charges(p(1:4),p(5:8),Cartesian_Mills), ...
                             Test_E_Values, sigma, m, 2*n_params);

% Nonlinear constraints: |Q_P|/|Q_N| <= Q_ratio_max and N/P altitude separation
%   CG: z_N >= z_P + Min_z_separation     IC: z_P >= z_N + Min_z_separation
if strcmpi(Lightning_Type, 'CG')
    Ncj=@(p) deal([abs(p(5))/max(abs(p(1)),0.01)-Q_ratio_max; ...
                   (p(8)+Min_z_separation)-p(4)],[]);
else
    Ncj=@(p) deal([abs(p(5))/max(abs(p(1)),0.01)-Q_ratio_max; ...
                   (p(4)+Min_z_separation)-p(8)],[]);
end

opt_j=optimoptions('fmincon','Display','off','Algorithm','sqp',...
    'TolFun',1e-12,'TolX',1e-12,'TolCon',1e-8,'MaxIterations',10000,'MaxFunctionEvaluations',100000);

jstarts={}; jlabels={};
if ~any(isnan(DR_params_1))&&~any(isnan(DR_params_2))
    p0j=max([DR_params_1,DR_params_2],lb_j); p0j=min(p0j,ub_j);
    jstarts{end+1}=p0j;  jlabels{end+1}='DR seed';
    pm=p0j; pm(8)=(P_z_lo+P_z_hi)/2; jstarts{end+1}=pm;  jlabels{end+1}='DR seed, P z mid';
    pm2=pm; pm2(4)=(N_z_lo+N_z_hi)/2; jstarts{end+1}=pm2;  jlabels{end+1}='DR seed, N+P z mid';
end
n_jg=4; gxN=linspace(x_lo_jN,x_hi_jN,n_jg); gyN=linspace(y_lo_jN,y_hi_jN,n_jg);
gxP=linspace(x_lo_jP,x_hi_jP,n_jg); gyP=linspace(y_lo_jP,y_hi_jP,n_jg);
gz1=linspace(N_z_lo,N_z_hi,3); gz2=linspace(P_z_lo,P_z_hi,3);
if strcmpi(Lightning_Type, 'CG')
    gq1=[-5,-15,-30]; gq2=[5,15,30];
else
    gq1=[5,15,30]; gq2=[-30,-15,-5];
end
bj=inf; bp=[];

% 4^4 x 3^2 x 3^2 grid; (xi,yi) index the N box, (xi2,yi2) the P box.
for xi=1:n_jg;for yi=1:n_jg;for xi2=1:n_jg;for yi2=1:n_jg
for z1=1:3;for z2=1:3;for q1=1:3;for q2=1:3
    c8=[gq1(q1),gxN(xi),gyN(yi),gz1(z1),gq2(q2),gxP(xi2),gyP(yi2),gz2(z2)];
    q_ok  = abs(c8(5))/max(abs(c8(1)),0.01) <= Q_ratio_max;
    if strcmpi(Lightning_Type, 'CG')
        z_ok = c8(4)-c8(8) >= Min_z_separation;
    else
        z_ok = c8(8)-c8(4) >= Min_z_separation;
    end
    if q_ok && z_ok
        c=Csj(c8); if c<bj; bj=c; bp=c8; end
    end
end;end;end;end;end;end;end;end
if ~isempty(bp); jstarts{end+1}=max(min(bp,ub_j),lb_j); jlabels{end+1}='grid best node'; end

% Optional spread starts across the whole feasible JOINT box (0 = off).
n_base_starts = numel(jstarts);
if JOINT_Extra_Starts_N > 0
    XS = spread_starts_JOINT(lb_j, ub_j, JOINT_Extra_Starts_N, Min_z_separation, ...
                             Q_ratio_max, Lightning_Type, JOINT_Extra_Starts_Seed);
    for ks = 1:size(XS,1)
        jstarts{end+1} = XS(ks,:); %#ok<AGROW>
        jlabels{end+1} = sprintf('spread #%d',ks); %#ok<AGROW>
    end
    log('  JOINT: %d base starts + %d spread starts (seed %d)\n', ...
        n_base_starts, size(XS,1), JOINT_Extra_Starts_Seed);
end

bcj=inf; JP1=DR_params_1; JP2=DR_params_2; best_k=0;
n_js = length(jstarts);  j_ef = nan(n_js,1);
if Log_Fmincon_Exits
    log('  --- fmincon exits: JOINT stage (%d starts, SQP, MaxIter=%d, MaxFunEval=%d; obj chi2 uses DOF=m-8) ---\n', ...
        n_js, opt_j.MaxIterations, opt_j.MaxFunctionEvaluations);
end
for k=1:n_js
    p0k=max(jstarts{k},lb_j); p0k=min(p0k,ub_j);
    try
        [pt,ct,ef_j,out_j]=fmincon(Csj,p0k,[],[],[],[],lb_j,ub_j,Ncj,opt_j);
        j_ef(k) = ef_j;
        rok=abs(pt(5))/max(abs(pt(1)),0.01)<=Q_ratio_max*1.05;
        if strcmpi(Lightning_Type, 'CG')
            zok = pt(4)-pt(8) >= Min_z_separation*0.95;
        else
            zok = pt(8)-pt(4) >= Min_z_separation*0.95;
        end
        accepted = ct<bcj&&rok&&zok;
        if accepted; bcj=ct; JP1=pt(1:4); JP2=pt(5:8); best_k=k; end
        if Log_Fmincon_Exits
            if accepted;      verdict = 'NEW BEST';
            elseif ~rok;      verdict = 'REJECTED: |Q_P|/|Q_N| ratio';
            elseif ~zok;      verdict = 'REJECTED: N-P z separation';
            else;             verdict = 'not better than best';
            end
            log_fmincon_exit(log, sprintf('JOINT %-18s', jlabels{k}), k, n_js, p0k([1 5]), pt([1 5]), ct, ef_j, out_j, ...
                             opt_j.MaxIterations, opt_j.MaxFunctionEvaluations, ...
                             sprintf('Q_N %+.2f->%+.2f | Q_P %+.2f->%+.2f C | %s', p0k(1), pt(1), p0k(5), pt(5), verdict));
        end
    catch ME
        if Log_Fmincon_Exits
            log('    [JOINT %2d/%2d %-18s] ERROR (start skipped): %s\n', k, n_js, jlabels{k}, ME.message);
        end
    end
end
if Log_Fmincon_Exits
    log('  JOINT exit summary: %s\n', fmincon_exit_summary(j_ef));
end
if JOINT_Extra_Starts_N > 0
    if best_k > n_base_starts
        log('  JOINT winning start: SPREAD #%d of %d (a base start did not win)\n', ...
            best_k-n_base_starts, numel(jstarts)-n_base_starts);
    elseif best_k > 0
        log('  JOINT winning start: BASE #%d of %d (no spread start beat it)\n', best_k, n_base_starts);
    else
        log('  JOINT winning start: none converged feasibly (DR seed returned)\n');
    end
end
Ej=EFM_E_Values_2_charges(JP1,JP2,Cartesian_Mills);
% Koshak et al. (2007) Eq. (1): DOF = m - n.  JOINT n = 8; DR n = 4.
chi_JOINT=compute_chi_square(Ej,Test_E_Values,sigma,m,2*n_params);
log('  Joint chi2=%.6f (m=%d, DOF=%d = m-8)\n', chi_JOINT,m,m-2*n_params);
log('  Joint N: Q=%+.3fC x=%.0f y=%.0f z=%.0fm\n',JP1(1),JP1(2),JP1(3),JP1(4));
log('  Joint P: Q=%+.3fC x=%.0f y=%.0f z=%.0fm\n',JP2(1),JP2(2),JP2(3),JP2(4));

chi2_per_mill_JOINT = ((Ej - Test_E_Values) ./ sigma).^2;


%% Pack
jt.JP1 = JP1;
jt.JP2 = JP2;
jt.chi_JOINT = chi_JOINT;
jt.chi2_per_mill_JOINT = chi2_per_mill_JOINT;
end
