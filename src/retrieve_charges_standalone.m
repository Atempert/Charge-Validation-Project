function result = retrieve_charges_standalone(mill_data_before, mill_data_after, opts)
%% RETRIEVE_CHARGES_STANDALONE  Koshak et al. (2007) two-charge retrieval: OFM -> DR -> JOINT.
%
%  Repo version.  Retrieval logic is unchanged from the version used for all
%  logged Run 1-4 results; only the option defaults / required options, header
%  and a dependency check were changed (see CHANGELOG.md, v1.0.0).
%
%  EXTERNAL DEPENDENCY
%    latlon2local(lat, lon, alt, origin) -> [x_m, y_m, z_m]  (project function,
%    NOT included in this file; keep your copy in src/).  Required by the mill
%    geometry and by the per-region XY constraints.
%  TOOLBOX: Optimization Toolbox (fmincon), Statistics not required.
%
%  PHYSICAL MODEL: DELTA E, NOT ABSOLUTE E
%    The input to every stage is  dE_i = E_after_i - E_before_i  at each mill.
%    The two output sources (N region, P region) are the charge moved/deposited
%    BY the flash.  Source model: point charge over a perfectly conducting
%    plane, E = -Q z / (2 pi eps0 R^3)  (image charge included).
%
%  SYNTAX
%    result = retrieve_charges_standalone(before, after, opts)
%
%  INPUTS  before / after  - E-field snapshots (V/m).  Struct (recommended):
%        s.fm_number : vector of FM numbers      s.efield_vm : values (NaN = no reading)
%      also accepted: 34-element FM-ordered vector, legacy 31/30-element
%      vectors, or a table.  A mill is used only if it is active on the flash
%      date and has a valid reading in BOTH snapshots.
%
%  OPTS  (REQUIRED = must be supplied; no silent science defaults)
%    REQUIRED  Q_ratio_max         max |Q_P|/|Q_N|  (JOINT constraint, "LPCR cap")
%    REQUIRED  N_z_lo, N_z_hi      N-region altitude box (m)
%    REQUIRED  P_z_lo, P_z_hi      P-region altitude box (m)
%    flash_date          datetime (UTC) of the flash (selects active mills)
%    Q_max               max |Q| for any source, C                   (default 100)
%    Min_z_separation    min altitude gap N-P, m                     (default 1500)
%    Lightning_Type      'CG' (N negative, P positive, N above P) or 'IC' (default 'CG')
%    Domain_Expansion    search domain = max mill x,y times this     (default 2.0)
%    Mill_Error_Fraction sigma_i = fraction * |dE_i|                 (default 0.10)
%    Sigma_Floor_Fraction sigma floor as fraction of RMS(dE)         (default 0.01)
%    Drop_Zero_DeltaE    remove mills with dE exactly 0              (default true)
%    JOINT_Extra_Starts_N / _Seed   extra spread JOINT starts, RNG seed (default 0 / 12345)
%    OFM_Only            stop after the OFM stages                   (default false)
%    Log_Fmincon_Exits   log why each fmincon run ended              (default false)
%    log_fid, label      log file id (1 = console) and a label
%    Per-region horizontal constraints on the JOINT boxes only (DR/OFM always
%    use the full network domain):
%      Use_N_XY_Constraint, N_XY_Center_lat/lon, N_XY_R_max_m
%      Use_P_XY_Constraint, P_XY_Center_lat/lon, P_XY_R_max_m
%      (legacy: Use_IAT_Constraint + IAT_lat/IAT_lon/IAT_R_max_m sets both)
%
%  OUTPUT (struct)
%    OFM_N / OFM_P, DR_N / DR_P, JOINT_N / JOINT_P   [Q x y z]  (C, m, local frame)
%    chi_OFM, chi_DR (DOF m-4), chi_JOINT (DOF m-8)  reduced chi-square
%    n_mills_used, fm_numbers_used, fm_skipped_*, sigma_Efield
%    chi2_per_mill_JOINT (sum/(m-8) = chi_JOINT), Cartesian_Mills_used
%    n_pos_mills, n_neg_mills, OFM_valid, OFM_Q1_valid, OFM_Q2_valid

%% =========================================================================
%  PARSE OPTIONS
%% =========================================================================
if nargin < 3 || isempty(opts); opts = struct(); end
if nargin < 2
    error('retrieve_charges_standalone: requires mill_data_before and mill_data_after.');
end
cfg = parse_retrieval_options(opts);

% settings needed by the log header below
log_fid    = cfg.log_fid;
label      = cfg.label;
flash_date = cfg.flash_date;

log = @(varargin) log_write(log_fid, varargin{:});

if ~isempty(label)
    log('\n================================================================\n');
    log('  CHARGE RETRIEVAL: %s\n', upper(label));
    log('  Flash date: %s UTC\n', datestr(flash_date,'yyyy-mm-dd HH:MM:SS.FFF'));
    log('================================================================\n');
end

%% =========================================================================
%  MILLS, ERROR MODEL AND SEARCH DOMAIN   (src/build_retrieval_problem.m)
%% =========================================================================
prob = build_retrieval_problem(mill_data_before, mill_data_after, cfg, log);

%% =========================================================================
%  STAGES 1-2: OFM, N REGION THEN P REGION   (src/run_OFM_stages.m)
%% =========================================================================
ofm = run_OFM_stages(prob, cfg, log);

OFM_Only = cfg.OFM_Only;
q_sol_vec_1 = ofm.q_sol_vec_1;
ofm1_valid = ofm.ofm1_valid;
q_sol_vec_2 = ofm.q_sol_vec_2;
ofm2_valid = ofm.ofm2_valid;
chi_OFM = ofm.chi_OFM;
n_used = prob.n_used;
valid_fm = prob.valid_fm;
if OFM_Only
    log('  OFM_Only = true -> stopping after the OFM stages (DR and JOINT not run).\n');
    result.OFM_N=q_sol_vec_1; result.OFM_P=q_sol_vec_2; result.chi_OFM=chi_OFM;
    result.OFM_Q1_valid=ofm1_valid; result.OFM_Q2_valid=ofm2_valid;
    result.OFM_valid=ofm1_valid&&ofm2_valid;
    result.n_mills_used=n_used; result.fm_numbers_used=valid_fm;
    return
end

%% =========================================================================
%  STAGE 3: DIMENSIONAL REDUCTION (DR) MULTI-START   (src/run_DR_stage.m)
%% =========================================================================
dr = run_DR_stage(prob, cfg, ofm, log);

%% =========================================================================
%  STAGE 4: JOINT 8-PARAMETER CONSTRAINED REFINEMENT, the reported solution   (src/run_JOINT_stage.m)
%% =========================================================================
jt = run_JOINT_stage(prob, cfg, dr, log);

Cartesian_Mills = prob.Cartesian_Mills;
decom_idx = prob.decom_idx;
n_neg = prob.n_neg;
n_pos = prob.n_pos;
n_skipped_nan = prob.n_skipped_nan;
n_used = prob.n_used;
nan_fm = prob.nan_fm;
no_after_fm = prob.no_after_fm;
no_before_fm = prob.no_before_fm;
no_either_fm = prob.no_either_fm;
not_yet_idx = prob.not_yet_idx;
registry = prob.registry;
sigma = prob.sigma;
valid_fm = prob.valid_fm;
chi_OFM = ofm.chi_OFM;
ofm1_valid = ofm.ofm1_valid;
ofm2_valid = ofm.ofm2_valid;
q_sol_vec_1 = ofm.q_sol_vec_1;
q_sol_vec_2 = ofm.q_sol_vec_2;
DR_params_1 = dr.DR_params_1;
DR_params_2 = dr.DR_params_2;
best_chi_DR = dr.best_chi_DR;
JP1 = jt.JP1;
JP2 = jt.JP2;
chi2_per_mill_JOINT = jt.chi2_per_mill_JOINT;
chi_JOINT = jt.chi_JOINT;

%% =========================================================================
%  PACK OUTPUT STRUCT
%% =========================================================================
result.OFM_N=q_sol_vec_1; result.OFM_P=q_sol_vec_2;
result.DR_N=DR_params_1;  result.DR_P=DR_params_2;
result.JOINT_N=JP1;        result.JOINT_P=JP2;
result.chi_OFM=chi_OFM; result.chi_DR=best_chi_DR;
result.chi_JOINT=chi_JOINT;
result.n_mills_used=n_used; result.fm_numbers_used=valid_fm;
result.n_mills_skipped=n_skipped_nan; result.fm_skipped_nan=nan_fm;
result.fm_skipped_no_before = no_before_fm;
result.fm_skipped_no_after  = no_after_fm;
result.fm_skipped_no_either = no_either_fm;
result.fm_skipped_decom   = double(registry.fm_number(decom_idx))';
result.fm_skipped_not_yet = double(registry.fm_number(not_yet_idx))';
result.sigma_Efield=sigma;
result.n_pos_mills=n_pos; result.n_neg_mills=n_neg;
result.OFM_valid=ofm1_valid&&ofm2_valid;
result.OFM_Q1_valid=ofm1_valid; result.OFM_Q2_valid=ofm2_valid;
result.chi2_per_mill_JOINT = chi2_per_mill_JOINT;
result.Cartesian_Mills_used = Cartesian_Mills;

end % retrieve_charges_standalone
