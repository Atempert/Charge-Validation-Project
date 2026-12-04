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
if exist('latlon2local','file') ~= 2
    error(['retrieve_charges_standalone: required function latlon2local.m not found on the MATLAB path. ', ...
           'Copy your project latlon2local.m into src/ (see README, Dependencies).']);
end
for req = {'Q_ratio_max','N_z_lo','N_z_hi','P_z_lo','P_z_hi'}
    if ~isfield(opts, req{1})
        error('retrieve_charges_standalone: required option opts.%s is missing (no silent defaults).', req{1});
    end
end

flash_date            = get_opt(opts,'flash_date', datetime('now','TimeZone','UTC'));
Mill_Error_Fraction   = get_opt(opts,'Mill_Error_Fraction', 0.10);
Sigma_Floor_Fraction  = get_opt(opts,'Sigma_Floor_Fraction', 0.01);
Q_max                 = get_opt(opts,'Q_max',               100);
Q_ratio_max           = opts.Q_ratio_max;
Min_z_separation      = get_opt(opts,'Min_z_separation',    1500);
N_z_lo                = opts.N_z_lo;
N_z_hi                = opts.N_z_hi;
P_z_lo                = opts.P_z_lo;
P_z_hi                = opts.P_z_hi;
Lightning_Type        = get_opt(opts,'Lightning_Type',      'CG');
Domain_Expansion      = get_opt(opts,'Domain_Expansion',    2.0);
Use_IAT_Constraint    = get_opt(opts,'Use_IAT_Constraint',  false);
IAT_lat               = get_opt(opts,'IAT_lat',             28 + 31/60 + 5.89/3600);
IAT_lon               = get_opt(opts,'IAT_lon',             -(80 + 39/60 + 25.18/3600));
IAT_R_max_m           = get_opt(opts,'IAT_R_max_m',         15000);

Use_N_XY_Constraint   = get_opt(opts,'Use_N_XY_Constraint',  Use_IAT_Constraint);
N_XY_Center_lat       = get_opt(opts,'N_XY_Center_lat',      IAT_lat);
N_XY_Center_lon       = get_opt(opts,'N_XY_Center_lon',      IAT_lon);
N_XY_R_max_m          = get_opt(opts,'N_XY_R_max_m',         IAT_R_max_m);
Use_P_XY_Constraint   = get_opt(opts,'Use_P_XY_Constraint',  Use_IAT_Constraint);
P_XY_Center_lat       = get_opt(opts,'P_XY_Center_lat',      IAT_lat);
P_XY_Center_lon       = get_opt(opts,'P_XY_Center_lon',      IAT_lon);
P_XY_R_max_m          = get_opt(opts,'P_XY_R_max_m',         IAT_R_max_m);
JOINT_Extra_Starts_N    = get_opt(opts,'JOINT_Extra_Starts_N',    0);
JOINT_Extra_Starts_Seed = get_opt(opts,'JOINT_Extra_Starts_Seed', 12345);
Log_Fmincon_Exits       = get_opt(opts,'Log_Fmincon_Exits',       false);
OFM_Only                = get_opt(opts,'OFM_Only',                false);
Drop_Zero_DeltaE        = get_opt(opts,'Drop_Zero_DeltaE',        true);
log_fid               = get_opt(opts,'log_fid',             1);
label                 = get_opt(opts,'label',               '');

if ~isdatetime(flash_date)
    flash_date = datetime(flash_date,'TimeZone','UTC');
elseif isempty(flash_date.TimeZone) || strcmp(flash_date.TimeZone,'')
    flash_date.TimeZone = 'UTC';
end

log = @(varargin) log_write(log_fid, varargin{:});

if ~isempty(label)
    log('\n================================================================\n');
    log('  CHARGE RETRIEVAL: %s\n', upper(label));
    log('  Flash date: %s UTC\n', datestr(flash_date,'yyyy-mm-dd HH:MM:SS.FFF'));
    log('================================================================\n');
end

%% =========================================================================
%  MILL REGISTRY AND ACTIVE MILLS FOR THE FLASH DATE
%% =========================================================================
registry = ksc_mill_registry();

fm_to_reg = zeros(1, 36);
for k = 1:numel(registry.fm_number)
    fm_to_reg(registry.fm_number(k)) = k;
end

is_commissioned  = registry.active_date <= flash_date;
is_not_decom     = isnat(registry.decom_date) | registry.decom_date > flash_date;
is_active        = is_commissioned & is_not_decom;

active_fm = double(registry.fm_number(is_active));
n_active  = numel(active_fm);

log('  Active mills for flash date: %d\n', n_active);

not_yet_idx = find(~is_commissioned);
for k = 1:numel(not_yet_idx)
    i = not_yet_idx(k);
    log('  [NOT YET] FM%02d excluded - commissioned %s\n', ...
        registry.fm_number(i), datestr(registry.active_date(i),'yyyy-mm-dd'));
end

decom_idx = find(is_commissioned & ~is_not_decom);
for k = 1:numel(decom_idx)
    i = decom_idx(k);
    log('  [DECOM] FM%02d excluded - %s\n', registry.fm_number(i), registry.notes{i});
end

%% =========================================================================
%  PARSE BOTH SNAPSHOTS
%% =========================================================================
log('  --- BEFORE snapshot ---\n');
[fm_b, ef_b] = parse_mill_input(mill_data_before, log);
log('  --- AFTER snapshot ---\n');
[fm_a, ef_a] = parse_mill_input(mill_data_after, log);

input_fm_either = unique([fm_b(:); fm_a(:)]);
extra_fm = input_fm_either(~ismember(input_fm_either, active_fm));
if ~isempty(extra_fm)
    log('  [WARN] Input contains data for inactive/decommissioned FM%s - ignored\n', ...
        strjoin(arrayfun(@(x)sprintf('%02d',x), extra_fm','UniformOutput',false),', FM'));
end

%% =========================================================================
%  FM-INDEXED ARRAYS AND DELTA E
%% =========================================================================
ef_before_full = NaN(1,35);
for k = 1:numel(fm_b)
    if fm_b(k)>=1 && fm_b(k)<=35; ef_before_full(fm_b(k)) = ef_b(k); end
end
ef_after_full = NaN(1,35);
for k = 1:numel(fm_a)
    if fm_a(k)>=1 && fm_a(k)<=35; ef_after_full(fm_a(k)) = ef_a(k); end
end

delta_E_full = ef_after_full - ef_before_full;

have_before = ~isnan(ef_before_full);
have_after  = ~isnan(ef_after_full);

active_mask     = false(1,35); active_mask(active_fm) = true;
valid_mask_full = active_mask & have_before & have_after;

valid_fm = find(valid_mask_full);
valid_ef = delta_E_full(valid_fm)';

no_before_fm = find(active_mask & ~have_before &  have_after);
no_after_fm  = find(active_mask &  have_before & ~have_after);
no_either_fm = find(active_mask & ~have_before & ~have_after);
nan_fm       = sort([no_before_fm, no_after_fm, no_either_fm]);

n_used          = numel(valid_fm);
n_skipped_nan   = numel(nan_fm);

log('  Mills used in retrieval  : %d\n', n_used);
if ~isempty(no_before_fm)
    log('  [SKIP] %d mill(s) missing BEFORE reading: FM%s\n', numel(no_before_fm), ...
        strjoin(arrayfun(@(x)sprintf('%02d',x), no_before_fm,'UniformOutput',false),', FM'));
end
if ~isempty(no_after_fm)
    log('  [SKIP] %d mill(s) missing AFTER reading: FM%s\n', numel(no_after_fm), ...
        strjoin(arrayfun(@(x)sprintf('%02d',x), no_after_fm,'UniformOutput',false),', FM'));
end
if ~isempty(no_either_fm)
    log('  [SKIP] %d mill(s) missing BOTH readings: FM%s\n', numel(no_either_fm), ...
        strjoin(arrayfun(@(x)sprintf('%02d',x), no_either_fm,'UniformOutput',false),', FM'));
end
if n_used < 8
    warning('retrieve_charges_standalone:fewMills', ...
        'Only %d mills have a valid before/after pair. JOINT (8 unknowns) needs m > 8.', n_used);
    log('  *** WARNING: only %d valid mills - retrieval may be unreliable ***\n', n_used);
end

%% =========================================================================
%  ZERO-DELTA-E CHECK (a mill with pre == post exactly)
%% =========================================================================
zero_dE = (valid_ef(:) == 0);
if any(zero_dE)
    log('  [WARN] %d mill(s) with DeltaE exactly 0 (pre == post):', sum(zero_dE));
    for i = find(zero_dE)'
        log('  FM%02d (pre=%.2f, post=%.2f V/m)', valid_fm(i), ef_before_full(valid_fm(i)), ef_after_full(valid_fm(i)));
    end
    log('\n');
    log('         OFM cannot use a zero reading (|E|^(-2/3) undefined) -> every OFM attempt is skipped.\n');
    if Drop_Zero_DeltaE
        log('         Drop_Zero_DeltaE = true -> removed from the retrieval (data-validity rule; label this run).\n');
        valid_fm = valid_fm(~zero_dE');  valid_ef = valid_ef(~zero_dE);
        n_used = numel(valid_fm);
        log('  Mills used in retrieval  : %d (after zero-DeltaE removal)\n', n_used);
    else
        log('         Drop_Zero_DeltaE = false -> kept in the retrieval.\n');
    end
end

%% =========================================================================
%  CARTESIAN MILL POSITIONS (local frame, origin = SW corner of the network)
%% =========================================================================
Origin_SW_Corner = [28.2955560, -80.9352780, 0];

no_coord = valid_fm(isnan(registry.lat(fm_to_reg(valid_fm))));
if ~isempty(no_coord)
    log('  *** WARNING: FM%s have no coordinates in registry - excluded ***\n', ...
        strjoin(arrayfun(@(x)sprintf('%02d',x), no_coord,'UniformOutput',false),', FM'));
    coord_ok = ~isnan(registry.lat(fm_to_reg(valid_fm)));
    valid_fm = valid_fm(coord_ok);
    valid_ef = valid_ef(coord_ok);
    n_used   = numel(valid_fm);
end

Cartesian_Mills = zeros(n_used, 2);
for i = 1:n_used
    ri = fm_to_reg(valid_fm(i));
    [Cartesian_Mills(i,1), Cartesian_Mills(i,2)] = ...
        latlon2local(registry.lat(ri), registry.lon(ri), 0, Origin_SW_Corner);
end

Test_E_Values = valid_ef(:);
m             = n_used;
n_params      = 4;

%% =========================================================================
%  MEASUREMENT ERROR MODEL - Koshak et al. (2007), Sec. 2
%% =========================================================================
sigma       = Mill_Error_Fraction * abs(Test_E_Values);
rms_dE      = rms(Test_E_Values);
sigma_floor = Sigma_Floor_Fraction * rms_dE;
n_floored   = sum(sigma < sigma_floor);
sigma       = max(sigma, sigma_floor);

log('  m=%d mills | RMS(DeltaE)=%.4f V/m | sigma_i = %.0f%% of |DeltaE_i| (per mill)\n', ...
    m, rms_dE, Mill_Error_Fraction*100);
log('    sigma range: [%.4f, %.4f] V/m  (mean %.4f V/m)\n', min(sigma), max(sigma), mean(sigma));
if n_floored > 0
    log('    [FLOOR] %d mill(s) had sigma below the %.1f%% RMS floor - floored to %.4f V/m\n', ...
        n_floored, Sigma_Floor_Fraction*100, sigma_floor);
end

%% =========================================================================
%  OFM NETWORK MATRIX AND SPATIAL DOMAIN
%% =========================================================================
[Network_Matrix, ~] = Kernel_Constructor(Cartesian_Mills);

x_lo_net = 0;
x_hi_net = max(Cartesian_Mills(:,1)) * Domain_Expansion;
y_lo_net = 0;
y_hi_net = max(Cartesian_Mills(:,2)) * Domain_Expansion;

log('  Spatial domain: x=[%.0f, %.0f] m  y=[%.0f, %.0f] m  (Domain_Expansion=%.2f)\n', ...
    x_lo_net, x_hi_net, y_lo_net, y_hi_net, Domain_Expansion);
log('  Lightning type: %s | N-region (neg) z=[%d,%d] m | P-region (pos) z=[%d,%d] m\n', ...
    Lightning_Type, round(N_z_lo), round(N_z_hi), round(P_z_lo), round(P_z_hi));

% Per-region XY constraint on the JOINT boxes (DR and OFM keep the full domain).
if Use_N_XY_Constraint
    [x_Nc, y_Nc] = latlon2local(N_XY_Center_lat, N_XY_Center_lon, 0, Origin_SW_Corner);
    x_lo_jN = max(x_lo_net, x_Nc - N_XY_R_max_m);
    x_hi_jN = min(x_hi_net, x_Nc + N_XY_R_max_m);
    y_lo_jN = max(y_lo_net, y_Nc - N_XY_R_max_m);
    y_hi_jN = min(y_hi_net, y_Nc + N_XY_R_max_m);
    log('  N-region XY constraint: centre=(%.0f, %.0f) m  radius=%.0f m\n', x_Nc, y_Nc, N_XY_R_max_m);
    log('  JOINT N domain:         x=[%.0f, %.0f] m  y=[%.0f, %.0f] m\n', x_lo_jN, x_hi_jN, y_lo_jN, y_hi_jN);
else
    x_lo_jN = x_lo_net;  x_hi_jN = x_hi_net;
    y_lo_jN = y_lo_net;  y_hi_jN = y_hi_net;
end

if Use_P_XY_Constraint
    [x_Pc, y_Pc] = latlon2local(P_XY_Center_lat, P_XY_Center_lon, 0, Origin_SW_Corner);
    x_lo_jP = max(x_lo_net, x_Pc - P_XY_R_max_m);
    x_hi_jP = min(x_hi_net, x_Pc + P_XY_R_max_m);
    y_lo_jP = max(y_lo_net, y_Pc - P_XY_R_max_m);
    y_hi_jP = min(y_hi_net, y_Pc + P_XY_R_max_m);
    log('  P-region XY constraint: centre=(%.0f, %.0f) m  radius=%.0f m\n', x_Pc, y_Pc, P_XY_R_max_m);
    log('  JOINT P domain:         x=[%.0f, %.0f] m  y=[%.0f, %.0f] m\n', x_lo_jP, x_hi_jP, y_lo_jP, y_hi_jP);
else
    x_lo_jP = x_lo_net;  x_hi_jP = x_hi_net;
    y_lo_jP = y_lo_net;  y_hi_jP = y_hi_net;
end

%% =========================================================================
%  POLARITY DIAGNOSTIC
%% =========================================================================
n_pos = sum(Test_E_Values > 0);
n_neg = sum(Test_E_Values < 0);
if (n_pos==0)||(n_neg==0)
    log('  Polarity: MONOPOLAR (%d+, %d-)\n', n_pos, n_neg);
else
    log('  Polarity: MIXED (%d+, %d-) - OFM will likely fail (expected)\n', n_pos, n_neg);
end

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
                      'N_region', x_lo_net, x_hi_net, y_lo_net, y_hi_net, N_z_lo, N_z_hi, Lightning_Type);
if ofm1_valid
    log('  OFM Q1: Q=%+.3fC  x=%.0f  y=%.0f  z=%.0fm\n', q_sol_vec_1(1),q_sol_vec_1(2),q_sol_vec_1(3),q_sol_vec_1(4));
else
    log('  OFM Q1: failed\n');
    log('    OFM Q1 diagnostics (100 attempts; analytic solve is unconstrained, rejection is the acceptance test):\n');
    log('      attempt 1 analytic solution: Q=%+.2f C  x=%.0f  y=%.0f  z=%.0f m\n', ofm1_dg.a1);
    log('      acceptance box: x=[%.0f,%.0f] y=[%.0f,%.0f] z=[%.0f,%.0f] m, |Q|<=100 C, CG sign\n', ...
        x_lo_net,x_hi_net,y_lo_net,y_hi_net,N_z_lo,N_z_hi);
    log('      attempts solved: %d | skipped (zero/NaN E: %d, mixed sign: %d, no real solution: %d)\n', ...
        ofm1_dg.n_solved, ofm1_dg.n_zero, ofm1_dg.n_mixed, ofm1_dg.n_disc);
    log('      of solved, outside xy box: %d | outside z box: %d | |Q|>100 C: %d | wrong sign: %d (non-exclusive)\n', ...
        ofm1_dg.n_xy, ofm1_dg.n_z, ofm1_dg.n_qmag, ofm1_dg.n_qsign);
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
                          'P_region', x_lo_net, x_hi_net, y_lo_net, y_hi_net, P_z_lo, P_z_hi, Lightning_Type);
    if ofm2_valid
        log('  OFM Q2: Q=%+.3fC  x=%.0f  y=%.0f  z=%.0fm\n', q_sol_vec_2(1),q_sol_vec_2(2),q_sol_vec_2(3),q_sol_vec_2(4));
    else
        log('  OFM Q2: failed on residual\n');
        log('    OFM Q2 diagnostics (residual = dE - Q1 field; %d of %d mills have residual of one sign: +%d / -%d):\n', ...
            max(sum(E_res2>0),sum(E_res2<0)), numel(E_res2), sum(E_res2>0), sum(E_res2<0));
        log('      attempt 1 analytic solution: Q=%+.2f C  x=%.0f  y=%.0f  z=%.0f m\n', ofm2_dg.a1);
        log('      acceptance box: x=[%.0f,%.0f] y=[%.0f,%.0f] z=[%.0f,%.0f] m, |Q|<=100 C, CG sign\n', ...
            x_lo_net,x_hi_net,y_lo_net,y_hi_net,P_z_lo,P_z_hi);
        log('      attempts solved: %d | skipped (zero/NaN E: %d, mixed sign: %d, no real solution: %d)\n', ...
            ofm2_dg.n_solved, ofm2_dg.n_zero, ofm2_dg.n_mixed, ofm2_dg.n_disc);
        log('      of solved, outside xy box: %d | outside z box: %d | |Q|>100 C: %d | wrong sign: %d (non-exclusive)\n', ...
            ofm2_dg.n_xy, ofm2_dg.n_z, ofm2_dg.n_qmag, ofm2_dg.n_qsign);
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

if OFM_Only
    log('  OFM_Only = true -> stopping after the OFM stages (DR and JOINT not run).\n');
    result.OFM_N=q_sol_vec_1; result.OFM_P=q_sol_vec_2; result.chi_OFM=chi_OFM;
    result.OFM_Q1_valid=ofm1_valid; result.OFM_Q2_valid=ofm2_valid;
    result.OFM_valid=ofm1_valid&&ofm2_valid;
    result.n_mills_used=n_used; result.fm_numbers_used=valid_fm;
    return
end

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

%% =========================================================================
%%  LOCAL HELPER FUNCTIONS
%% =========================================================================

function [fm_nums, ef_vals] = parse_mill_input(mill_data, log_fn)
    CURRENT_31=[1,2,4,5,6,7,8,9,10,11,12,14,15,16,17,18,19,20,21,22,...
                24,25,26,27,28,29,30,31,32,34,35];
    CURRENT_30=[1,2,4,5,6,7,8,9,10,11,12,14,15,16,17,18,19,20,21,22,...
                24,25,26,27,28,29,30,31,32,34];
    if isstruct(mill_data)
        if ~isfield(mill_data,'fm_number')||~isfield(mill_data,'efield_vm')
            error('Struct input must have fields ''fm_number'' and ''efield_vm''.');
        end
        fm_nums=double(mill_data.fm_number(:)); ef_vals=double(mill_data.efield_vm(:));
        if numel(fm_nums)~=numel(ef_vals)
            error('fm_number and efield_vm must have the same length.');
        end
        log_fn('  Input: struct (%d entries)\n',numel(fm_nums));
    elseif isnumeric(mill_data)
        n=numel(mill_data);
        if n==34
            reg_tmp = ksc_mill_registry();
            fm_nums = double(reg_tmp.fm_number);
            ef_vals = double(mill_data(:));
            log_fn('  Input: 34-element FM-indexed vector (FM01-FM35, no FM03)\n');
        elseif n==31
            fm_nums=CURRENT_31(:); ef_vals=double(mill_data(:));
            log_fn('  Input: 31-element legacy positional vector (post-2021 active set)\n');
        elseif n==30
            fm_nums=CURRENT_30(:); ef_vals=double(mill_data(:));
            log_fn('  Input: 30-element legacy positional vector (2020-2021 active set)\n');
        else
            error(['Numeric input: expected 34 (FM-indexed), 31 (post-2021), or 30 (2020-2021). '...
                   'Got %d. Use struct format {fm_number, efield_vm} for other configurations.'],n);
        end
    elseif istable(mill_data)
        cn=lower(mill_data.Properties.VariableNames);
        fc=find(contains(cn,{'fm','mill','number'}),1);
        ec=find(contains(cn,{'efield','e_field','field','vm','v/m'}),1);
        if isempty(fc)||isempty(ec)
            error('Table must have a mill-number column and an E-field column.');
        end
        fr=mill_data{:,fc};
        if iscell(fr)||isstring(fr)
            fm_nums=zeros(numel(fr),1);
            for k=1:numel(fr); s=regexprep(char(fr(k)),'[Ff][Mm]',''); fm_nums(k)=str2double(s); end
        else; fm_nums=double(fr(:)); end
        ef_vals=double(mill_data{:,ec});
        log_fn('  Input: table (%d rows)\n',height(mill_data));
    else
        error('mill_data must be a struct, numeric vector, or table.');
    end
    bad = fm_nums<1 | fm_nums>35 | ~isfinite(fm_nums);
    if any(bad)
        log_fn('  [WARN] %d entries with FM number out of range (1-35) - removed\n',sum(bad));
        fm_nums(bad)=[]; ef_vals(bad)=[];
    end
    fm03 = fm_nums==3;
    if any(fm03)
        log_fn('  [WARN] FM03 does not exist in the KSC-ER network - entry removed\n');
        fm_nums(fm03)=[]; ef_vals(fm03)=[];
    end
end

function val=get_opt(opts,field,default)
    if isfield(opts,field); val=opts.(field); else; val=default; end
end

function log_write(fid,fmt,varargin)
    msg=sprintf(fmt,varargin{:}); fprintf('%s',msg);
    if fid~=1; fprintf(fid,'%s',msg); end
end

function [params_2,pinfo]=polish_P_region(params_1,E,CM,x_lo,x_hi,y_lo,y_hi,Pzl,Pzh,Qm)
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

function E=EFM_E_Values_1_charge(Q,CM)
    e_0=8.854e-12; c=2*pi*e_0;
    dx=CM(:,1)-Q(2); dy=CM(:,2)-Q(3); R2=dx.^2+dy.^2+Q(4)^2;
    E=-(Q(1)*Q(4))./(c*R2.^(3/2));
end

function E=EFM_E_Values_2_charges(Q1,Q2,CM)
    e_0=8.854e-12; c=2*pi*e_0;
    dx1=CM(:,1)-Q1(2); dy1=CM(:,2)-Q1(3); R1=dx1.^2+dy1.^2+Q1(4)^2;
    dx2=CM(:,1)-Q2(2); dy2=CM(:,2)-Q2(3); R2=dx2.^2+dy2.^2+Q2(4)^2;
    E=-((Q1(1)*Q1(4))./(c*R1.^(3/2))+(Q2(1)*Q2(4))./(c*R2.^(3/2)));
end

function [NM,DK]=Kernel_Constructor(CM)
    T=[CM(:,1).^2+CM(:,2).^2,-2*CM(:,1),-2*CM(:,2),ones(size(CM,1),1)];
    DK=T; NM=(T'*T)\T';
end

function [qv,valid,na,dg]=Charge_Solver_OFM(E,NM,region,xl,xh,yl,yh,zl,zh,lt)
    % OFM (Koshak et al. 2007, Eqs. 17-20).  Attempt 1 uses the data as-is;
    % attempts 2-100 add 6% multiplicative noise.  First attempt that lands
    % inside the acceptance box (domain, |Q|<=100 C, CG/IC sign) is returned.
    e_0=8.854e-12; c=2*pi*e_0;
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
        if x>=xl&&x<=xh&&y>=yl&&y<=yh&&z>=zl&&z<=zh&&abs(q)>0&&abs(q)<=100&&sc(q)
            qv=[q,x,y,z]; valid=true; return
        end
        if ~(x>=xl&&x<=xh&&y>=yl&&y<=yh); dg.n_xy=dg.n_xy+1; end
        if ~(z>=zl&&z<=zh);               dg.n_z=dg.n_z+1;  end
        if ~(abs(q)>0&&abs(q)<=100);      dg.n_qmag=dg.n_qmag+1; end
        if ~sc(q);                        dg.n_qsign=dg.n_qsign+1; end
    end
    if ~isempty(zs); dg.zr=[min(zs) max(zs)]; dg.qr=[min(qs) max(qs)]; end
end

function chi=DR_chi_square(p,E,CM,NM,sigma,m,n,xl,xh,yl,yh,Pzl,Pzh,Qm)
    [p2,v]=OFM_residual_solver(p,E,CM,NM,xl,xh,yl,yh,Pzl,Pzh);
    if ~v; p2=fast_linear_ls(p,E,CM,xl,xh,yl,yh,Pzl,Pzh,Qm); end
    if any(isnan(p2)); chi=1e12; return; end
    chi=compute_chi_square(EFM_E_Values_2_charges(p,p2,CM),E,sigma,m,n);
end

function [p2,v]=OFM_residual_solver(p1,E,CM,NM,xl,xh,yl,yh,Pzl,Pzh)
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

function p2=fast_linear_ls(p1,E,CM,xl,xh,yl,yh,Pzl,Pzh,Qm)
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

function X = spread_starts_JOINT(lb, ub, n, Min_sep, Q_ratio_max, lt, seed)
%SPREAD_STARTS_JOINT  n feasible starting points spread across the 8-D JOINT box.
%  Latin-hypercube pool (private RNG stream) -> keep ratio/z-separation feasible,
%  |Q|>=2 C candidates -> farthest-point (maximin) selection seeded at the box centre.
%  Parameter order: [Q_N x_N y_N z_N Q_P x_P y_P z_P].
    rs = RandStream('twister','Seed',seed);
    d  = numel(lb);
    M  = max(600, 80*n);
    U  = zeros(M,d);
    for j = 1:d
        U(:,j) = (randperm(rs,M)' - rand(rs,M,1)) / M;
    end
    span = max(ub(:)' - lb(:)', eps);
    C    = repmat(lb(:)',M,1) + U .* repmat(span,M,1);

    q_ok = abs(C(:,5)) ./ max(abs(C(:,1)),0.01) <= Q_ratio_max;
    if strcmpi(lt,'CG')
        z_ok = (C(:,4) - C(:,8)) >= Min_sep;
    else
        z_ok = (C(:,8) - C(:,4)) >= Min_sep;
    end
    big_ok = abs(C(:,1)) >= 2 & abs(C(:,5)) >= 2;
    keep = q_ok & z_ok & big_ok;
    U = U(keep,:);  C = C(keep,:);
    if isempty(C); X = zeros(0,d); return; end

    n_pick = min(n, size(C,1));
    X = zeros(n_pick,d);
    [~,i0] = min(sum((U - 0.5).^2, 2));
    sel = i0;  X(1,:) = C(i0,:);
    dmin = sum((U - U(i0,:)).^2, 2);
    for k = 2:n_pick
        [~,inext] = max(dmin);
        sel(end+1) = inext; %#ok<AGROW>
        X(k,:) = C(inext,:);
        dmin = min(dmin, sum((U - U(inext,:)).^2, 2));
    end
end

function chi=compute_chi_square(Em,Eo,sigma,m,n)
    resid = (Em - Eo) ./ sigma;
    chi   = sum(resid.^2) / (m - n);
end

function log_fmincon_exit(log, tag, k, n, p0s, pends, chi, ef, out, maxit, maxfe, extra) %#ok<INUSL>
%LOG_FMINCON_EXIT  One log line saying why an fmincon run ended.
    if isstruct(out) && isfield(out,'iterations')
        it = out.iterations; fe = out.funcCount;
        if isfield(out,'constrviolation') && ~isempty(out.constrviolation); cv = sprintf('%.1e',out.constrviolation); else; cv = 'n/a'; end
        if isfield(out,'firstorderopt')   && ~isempty(out.firstorderopt);   fo = sprintf('%.1e',out.firstorderopt);   else; fo = 'n/a'; end
    else
        it = NaN; fe = NaN; cv = 'n/a'; fo = 'n/a';
    end
    log('    [%s %2d/%2d] exit=%2d (%s) | iter=%d/%d  feval=%d/%d | constr viol=%s  1st-order opt=%s | chi2=%.4f | %s\n', ...
        strtrim(tag), k, n, ef, fmincon_reason(ef, it, maxit, fe, maxfe), it, maxit, fe, maxfe, cv, fo, chi, extra);
end

function r = fmincon_reason(ef, it, maxit, fe, maxfe)
    if isnan(ef); r = 'no exit flag (run failed)'; return; end
    switch ef
        case 1;  r = 'converged: first-order optimality';
        case 2;  r = 'converged: step size below TolX';
        case 3;  r = 'converged: objective change below TolFun';
        case 4;  r = 'converged: search direction below step tol';
        case 5;  r = 'converged: directional derivative below tol';
        case 0
            if nargin >= 5 && it >= maxit;  r = 'STOPPED: max iterations';
            elseif nargin >= 5 && fe >= maxfe; r = 'STOPPED: max function evaluations';
            else; r = 'STOPPED: iteration/evaluation limit';
            end
        case -1; r = 'stopped by output function';
        case -2; r = 'NO FEASIBLE POINT found';
        otherwise; r = 'other';
    end
end

function s = fmincon_exit_summary(ef)
    n_conv = sum(ef>=1 & ef<=5);  n_lim = sum(ef==0);
    n_bad  = sum(ef<0 | isnan(ef));
    s = sprintf('%d converged on tolerance | %d hit iteration/evaluation limit | %d infeasible/failed (of %d)', ...
                n_conv, n_lim, n_bad, numel(ef));
end

function t = ternary_str(c, a, b)
    if c; t = a; else; t = b; end
end

function registry = ksc_mill_registry()
% KSC-ER field-mill registry: position, commissioning and decommissioning dates.
fm  = [1,2,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,...
       26,27,28,29,30,31,32,33,34,35];
lat = [ ...
    28.70363328, 28.68754581, 28.66433003, 28.65818442, 28.64397406, ...
    28.64237606, 28.63887583, 28.62141806, 28.62412494, 28.60576031, ...
    28.60226208, 28.60204986, 28.57852431, 28.57675722, 28.57529606, ...
    28.56204775, 28.55517669, 28.54948392, 28.54170181, 28.52575131, ...
    28.50692750, 28.47858928, 28.47677200, 28.42473547, 28.54937547, ...
    28.50308214, 28.46023958, 28.46256017, 28.47511169, 28.42033100, ...
    28.43688014, 28.41531683, 28.44982481, 28.60148381 ...
];
lon = [ ...
    -80.66856886, -80.71951397, -80.63912575, -80.69935750, -80.66638800, ...
    -80.74761836, -80.62253764, -80.60797192, -80.70151281, -80.67387342, ...
    -80.64093842, -80.58942308, -80.60858731, -80.64310431, -80.57310919, ...
    -80.67002806, -80.70211531, -80.62038989, -80.64443092, -80.62209800, ...
    -80.69359086, -80.67486964, -80.67486400, -80.66379628, -80.56698797, ...
    -80.55812403, -80.52722439, -80.58355694, -80.55841622, -80.59115600, ...
    -80.58009844, -80.60581564, -80.56349928, -80.59033664 ...
];
elev_m = [ ...
    2.21, 1.66, 1.99, 1.56, 1.88, 1.61, 1.60, 1.60, 1.89, 2.91, ...
    1.48, 3.13, 3.07, 1.58, 4.68, 1.49, 2.22, 3.44, 2.72, 2.16, ...
    1.95, 3.54, 0.00, 1.81, 3.39, 2.88, 3.68, 2.76, 3.18, 0.00, ...
    3.24, 2.95, 3.68, 2.46 ...
];
epoch = datetime(1899,12,30,'TimeZone','UTC');
active_date = epoch + days([ ...
    35967, 35439, 35967, 35439, 36004, 35435, 35432, 36004, 35646, 35439, ...
    35652, 35652, 35439, 35783, 35433, 35439, 35434, 35652, 35444, 35783, ...
    35439, 35439, 37613, 35439, 35432, 35434, 35432, 35439, 36004, 37643, ...
    35486, 35439, 36000, 44308 ...
]);
n = numel(fm);
decom_date = NaT(1, n, 'TimeZone', 'UTC');
decom_date(fm == 13) = epoch + days(43886);
decom_date(fm == 23) = epoch + days(37550);
decom_date(fm == 33) = epoch + days(37643);
notes = repmat({'Active'}, 1, n);
notes{fm == 13} = 'Decommissioned 2020-02-25';
notes{fm == 23} = 'Decommissioned 2002-10-21; replaced by FM24 (2002-12-23)';
notes{fm == 24} = 'Commissioned 2002-12-23; replaced FM23';
notes{fm == 31} = 'Commissioned 2003-01-22; replaced FM33 (same day)';
notes{fm == 33} = 'Decommissioned 2003-01-22; replaced by FM31 (same day)';
notes{fm == 35} = 'Commissioned 2021-04-22';
registry.fm_number   = uint8(fm(:));
registry.lat         = lat(:);
registry.lon         = lon(:);
registry.elev_m      = elev_m(:);
registry.active_date = active_date(:);
registry.decom_date  = decom_date(:);
registry.notes       = notes(:);
end
