function prob = build_retrieval_problem(mill_data_before, mill_data_after, cfg, log)
%BUILD_RETRIEVAL_PROBLEM  Active mills, delta-E, mill geometry, error model, search domain.
%  Body moved verbatim from retrieve_charges_standalone.m.  Returns the data every stage uses
%  (Test_E_Values, Cartesian_Mills, sigma, Network_Matrix, domain bounds, mill bookkeeping).

%% Unpack settings from cfg
Domain_Expansion = cfg.Domain_Expansion;
Drop_Zero_DeltaE = cfg.Drop_Zero_DeltaE;
Lightning_Type = cfg.Lightning_Type;
Mill_Error_Fraction = cfg.Mill_Error_Fraction;
N_XY_Center_lat = cfg.N_XY_Center_lat;
N_XY_Center_lon = cfg.N_XY_Center_lon;
N_XY_R_max_m = cfg.N_XY_R_max_m;
N_z_hi = cfg.N_z_hi;
N_z_lo = cfg.N_z_lo;
P_XY_Center_lat = cfg.P_XY_Center_lat;
P_XY_Center_lon = cfg.P_XY_Center_lon;
P_XY_R_max_m = cfg.P_XY_R_max_m;
P_z_hi = cfg.P_z_hi;
P_z_lo = cfg.P_z_lo;
Sigma_Floor_Fraction = cfg.Sigma_Floor_Fraction;
Use_N_XY_Constraint = cfg.Use_N_XY_Constraint;
Use_P_XY_Constraint = cfg.Use_P_XY_Constraint;
flash_date = cfg.flash_date;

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


%% Pack problem data into prob
prob.Cartesian_Mills = Cartesian_Mills;
prob.Network_Matrix = Network_Matrix;
prob.Test_E_Values = Test_E_Values;
prob.decom_idx = decom_idx;
prob.m = m;
prob.n_neg = n_neg;
prob.n_params = n_params;
prob.n_pos = n_pos;
prob.n_skipped_nan = n_skipped_nan;
prob.n_used = n_used;
prob.nan_fm = nan_fm;
prob.no_after_fm = no_after_fm;
prob.no_before_fm = no_before_fm;
prob.no_either_fm = no_either_fm;
prob.not_yet_idx = not_yet_idx;
prob.registry = registry;
prob.sigma = sigma;
prob.valid_fm = valid_fm;
prob.x_hi_jN = x_hi_jN;
prob.x_hi_jP = x_hi_jP;
prob.x_hi_net = x_hi_net;
prob.x_lo_jN = x_lo_jN;
prob.x_lo_jP = x_lo_jP;
prob.x_lo_net = x_lo_net;
prob.y_hi_jN = y_hi_jN;
prob.y_hi_jP = y_hi_jP;
prob.y_hi_net = y_hi_net;
prob.y_lo_jN = y_lo_jN;
prob.y_lo_jP = y_lo_jP;
prob.y_lo_net = y_lo_net;
end
