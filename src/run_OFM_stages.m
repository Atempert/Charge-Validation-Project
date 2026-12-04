function ofm = run_OFM_stages(prob, cfg, log)
%RUN_OFM_STAGES  OFM stage 1 (N region) and stage 2 (P region on the residual), plus OFM chi-square.
%  Body moved verbatim from retrieve_charges_standalone.m.

%% Unpack
Lightning_Type = cfg.Lightning_Type;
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

%% =========================================================================
%  STAGE 1: OFM - N-REGION
%% =========================================================================
% CG: N region is negative.  OFM returns q with the sign of E, so E is negated
% for Stage 1 to obtain a negative N charge.  Positions depend only on |E|.
if strcmpi(Lightning_Type,'CG')
    E_ofm1 = -Test_E_Values;
else
    E_ofm1 = Test_E_Values;
end
[q_sol_vec_1, ofm1_valid, ~, ofm1_dg] = ...
    Charge_Solver_OFM(E_ofm1, Network_Matrix, ...
                      'N_region', x_lo_net, x_hi_net, y_lo_net, y_hi_net, N_z_lo, N_z_hi, Lightning_Type, Q_max);
if ofm1_valid
    log('  OFM Q1: Q=%+.3fC  x=%.0f  y=%.0f  z=%.0fm\n', q_sol_vec_1(1),q_sol_vec_1(2),q_sol_vec_1(3),q_sol_vec_1(4));
else
    log('  OFM Q1: failed\n');
    log('    OFM Q1 diagnostics (100 attempts; analytic solve is unconstrained, rejection is the acceptance test):\n');
    log('      attempt 1 analytic solution: Q=%+.2f C  x=%.0f  y=%.0f  z=%.0f m\n', ofm1_dg.a1);
    log('      acceptance box: x=[%.0f,%.0f] y=[%.0f,%.0f] z=[%.0f,%.0f] m, |Q|<=%g C, CG sign\n', ...
        x_lo_net,x_hi_net,y_lo_net,y_hi_net,N_z_lo,N_z_hi,Q_max);
    log('      attempts solved: %d | skipped (zero/NaN E: %d, mixed sign: %d, no real solution: %d)\n', ...
        ofm1_dg.n_solved, ofm1_dg.n_zero, ofm1_dg.n_mixed, ofm1_dg.n_disc);
    log('      of solved, outside xy box: %d | outside z box: %d | |Q|>%g C: %d | wrong sign: %d (non-exclusive)\n', ...
        ofm1_dg.n_xy, ofm1_dg.n_z, Q_max, ofm1_dg.n_qmag, ofm1_dg.n_qsign);
    log('      analytic z range over attempts: [%.0f, %.0f] m | Q range: [%+.1f, %+.1f] C\n', ofm1_dg.zr, ofm1_dg.qr);
end

%% =========================================================================
%  STAGE 2: OFM - P-REGION (RESIDUAL)
%% =========================================================================
if ofm1_valid
    E_from_Q1 = EFM_E_Values_1_charge(q_sol_vec_1, Cartesian_Mills);
    E_res2     = Test_E_Values - E_from_Q1;
    % CG: P region is positive; after removing the N contribution the residual
    % is negative, so it is negated before OFM.
    if strcmpi(Lightning_Type,'CG')
        E_ofm2 = -E_res2;
    else
        E_ofm2 = E_res2;
    end
    [q_sol_vec_2, ofm2_valid, ~, ofm2_dg] = ...
        Charge_Solver_OFM(E_ofm2, Network_Matrix, ...
                          'P_region', x_lo_net, x_hi_net, y_lo_net, y_hi_net, P_z_lo, P_z_hi, Lightning_Type, Q_max);
    if ofm2_valid
        log('  OFM Q2: Q=%+.3fC  x=%.0f  y=%.0f  z=%.0fm\n', q_sol_vec_2(1),q_sol_vec_2(2),q_sol_vec_2(3),q_sol_vec_2(4));
    else
        log('  OFM Q2: failed on residual\n');
        log('    OFM Q2 diagnostics (residual = dE - Q1 field; %d of %d mills have residual of one sign: +%d / -%d):\n', ...
            max(sum(E_res2>0),sum(E_res2<0)), numel(E_res2), sum(E_res2>0), sum(E_res2<0));
        log('      attempt 1 analytic solution: Q=%+.2f C  x=%.0f  y=%.0f  z=%.0f m\n', ofm2_dg.a1);
        log('      acceptance box: x=[%.0f,%.0f] y=[%.0f,%.0f] z=[%.0f,%.0f] m, |Q|<=%g C, CG sign\n', ...
            x_lo_net,x_hi_net,y_lo_net,y_hi_net,P_z_lo,P_z_hi,Q_max);
        log('      attempts solved: %d | skipped (zero/NaN E: %d, mixed sign: %d, no real solution: %d)\n', ...
            ofm2_dg.n_solved, ofm2_dg.n_zero, ofm2_dg.n_mixed, ofm2_dg.n_disc);
        log('      of solved, outside xy box: %d | outside z box: %d | |Q|>%g C: %d | wrong sign: %d (non-exclusive)\n', ...
            ofm2_dg.n_xy, ofm2_dg.n_z, Q_max, ofm2_dg.n_qmag, ofm2_dg.n_qsign);
        log('      analytic z range over attempts: [%.0f, %.0f] m | Q range: [%+.1f, %+.1f] C\n', ofm2_dg.zr, ofm2_dg.qr);
        q_sol_vec_2=[NaN,NaN,NaN,NaN];
    end
else
    q_sol_vec_2=[NaN,NaN,NaN,NaN]; ofm2_valid=false;
end

if ofm1_valid && ofm2_valid
    E_OFM_2 = EFM_E_Values_2_charges(q_sol_vec_1,q_sol_vec_2,Cartesian_Mills);
    chi_OFM = compute_chi_square(E_OFM_2,Test_E_Values,sigma,m,n_params);
    log('  OFM chi2=%.6f (DOF=%d)\n', chi_OFM, m-n_params);
else
    chi_OFM=NaN;
end


%% Pack
ofm.q_sol_vec_1 = q_sol_vec_1;
ofm.ofm1_valid = ofm1_valid;
ofm.q_sol_vec_2 = q_sol_vec_2;
ofm.ofm2_valid = ofm2_valid;
ofm.chi_OFM = chi_OFM;
end
