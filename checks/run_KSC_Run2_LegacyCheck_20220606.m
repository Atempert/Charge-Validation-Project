%% ========================================================================
%  run_KSC_Run2_LegacyCheck_20220606.m  (copy of run_KSC_Runs1to4.m with legacy-check settings)
%
%  Single-flash driver for the Koshak et al. (2007) two-charge retrieval at KSC.
%  Solves Runs 1, 2, 3 and 4 for ONE flash / ONE (pre, post) window and writes
%  a results table (log, CSV, MAT).  NO sweeps, NO sensitivity blocks.
%
%  Run definitions (all use JOINT as the reported solution; chi2 DOF = m - 8):
%    Run 1  fixed z boxes  (N 5000-8000 m, P 1000-6000 m);  x,y unlimited (full network domain)
%    Run 2  same fixed z boxes;                              x,y of N and P limited to IAT +/- R
%    Run 3  sounding z boxes (P: 0C .. -10C - buffer; N: -10C + buffer .. -20C);
%                                                            x,y of N and P limited to IAT +/- R
%    Run 4  Run 3 z boxes;  N x,y centred on the radar max-dBZ point at -20C (+/- R);
%                                                            P x,y limited to IAT +/- R
%
%  Requires on the MATLAB path:  src/retrieve_charges_standalone.m  and
%  latlon2local.m (project function; see README).  Optimization Toolbox.
%
%  USAGE:  1) edit the SETTINGS block below (flash, window, paths, tower charge);
%          2) run the script (F5).  Results: results/<timestamp>_<Flash_ID>_*.{txt,csv,mat}
%
%  Percent convention: pct = (|Q_retrieved| - |Q_tower|) / |Q_tower| * 100  (negative = underestimate).
%% ========================================================================
clear; clc;
Repo_Root = fileparts(mfilename('fullpath'));
if exist(fullfile(Repo_Root,'src'),'dir') ~= 7; Repo_Root = fileparts(Repo_Root); end   % script may live in checks/
addpath(fullfile(Repo_Root, 'src'));
if exist('latlon2local','file') ~= 2
    error('latlon2local.m not found on the MATLAB path. Copy your project copy into src/ (see README).');
end

%% ========================================================================
%  SETTINGS  (edit this block only)
%% ========================================================================
% ---- Flash and window ---------------------------------------------------
Flash_ID    = 'KSC_20220606_F1';          % must exist in flash_reference_data() below
Stroke_Time = datetime('2022-06-06 17:18:07.700', ...   % IAT stroke on the EFM clock (NLDN time + EFM offset)
                       'InputFormat','yyyy-MM-dd HH:mm:ss.SSS','TimeZone','UTC');
Pre_Offset_ms  = 200;                     % pre  sample = Stroke_Time - Pre_Offset_ms
Post_Offset_ms = 40;                      % post sample = Stroke_Time + Post_Offset_ms
Exp_Charge_Manual_C = -12.377;            % tower charge, stored NEGATIVE for negative CG (used only for the % column)
Flash_Notes = 'LEGACY CHECK of the 2026-09-23 sweep-script Run 2: pre -200 ms / post +40 ms (window brackets the earlier strokes), no spread starts, ratio cap 4.0. Target: N -20.163 C, P +8.913 C, total -11.250 C, chi2red(m-8) ~1.803 (old log chi2 1.5146 on m-4).';

% ---- Data ---------------------------------------------------------------
EFM_csv_path = 'H:\My Drive\Graduate School\Research - GPL\KSC IAT Current Waveforms\KSC EFM Network Data\50 hz\06_06_2022\efield_50Hz_20220606.csv';  % *** FIX *** your path
Xlsx_timestamp_col = 'Timestamp';
Xlsx_timestamp_fmt = 'yyyy-MM-dd HH:mm:ss.SSS';
Xlsx_timestamp_tz  = 'UTC';
EFM_sample_rate_Hz = 50;
Force_Exclude_Mills = [];                 % FM numbers to null at BOTH samples (data-QC decision; log every use)

% ---- Which runs ---------------------------------------------------------
Runs_To_Run = [2];   % legacy check: Run 2 only

% ---- Retrieval options (shared by all runs) -----------------------------
LPCR_Max_Fraction  = 4.0;    % |Q_P| <= LPCR_Max_Fraction*|Q_N|.  0.50 = Run 5 / email convention; older v3 logs used 0.20.  *** match the comparison ***
Q_max              = 100;    % C
Min_z_separation   = 1500;   % m, N above P for CG
Mill_Error_Fraction  = 0.10; % sigma_i = 10% |dE_i|
Sigma_Floor_Fraction = 0.01; % floor at 1% RMS(dE)
Domain_Expansion   = 2.0;
JOINT_Extra_Starts_N = 0;    % spread JOINT starts (seed below).  10 reproduces the 2026-11-23 6/6/22 logs; later scripts used 50.
JOINT_Extra_Starts_Seed = 12345;
Log_Fmincon_Exits  = true;
Global_RNG_Seed    = [];     % [] = unseeded (as in all logged runs). OFM attempts 2-100 add 6% random noise, so seed (e.g. 1) for bit-reproducible repo regression tests.

% ---- Geometry -----------------------------------------------------------
IAT_lat     = 28 + 31/60 + 5.89/3600;
IAT_lon     = -(80 + 39/60 + 25.18/3600);
IAT_R_max_m = 15000;         % IAT xy radius (Runs 2-4)
Radar_R_max_m = 15000;       % radar-centred N-region radius (Run 4).  *** placeholder: same as IAT radius ***
Z_Boundary_Buffer_m = 800;   % buffer on each side of the -10C level (Runs 3-4); auto-grown if gap < Min_z_separation

% Fixed z boxes for Runs 1-2 (m).  *** Inferred from the Level 1/2 definitions (flowchart/handoff); verify against the original Run 1/2 logs. ***
Fixed_N_z = [5000 8000];
Fixed_P_z = [1000 6000];

% ---- Output -------------------------------------------------------------
Output_Dir = fullfile(Repo_Root, 'results');

%% ========================================================================
%  OUTPUT / LOG
%% ========================================================================
if ~exist(Output_Dir, 'dir'); mkdir(Output_Dir); end
stamp     = datestr(now, 'yyyy-mm-dd_HH-MM-SS');
base_name = fullfile(Output_Dir, sprintf('%s_%s_Run2LegacyCheck', stamp, Flash_ID));
log_fname = [base_name '_log.txt'];
fid_log   = fopen(log_fname, 'wt');
if fid_log == -1; warning('Cannot open log file; logging to console only.'); fid_log = 1; end
log = @(varargin) log_write(fid_log, varargin{:});
log('Run started : %s\n', stamp);
log('Script      : run_KSC_Runs1to4.m (repo v1.0.0, legacy Run 2 check)\n');
log('Flash       : %s | Stroke_Time %s UTC\n', Flash_ID, datestr(Stroke_Time,'yyyy-mm-dd HH:MM:SS.FFF'));
log('Window      : pre -%d ms | post +%d ms | tower %+.3f C\n', Pre_Offset_ms, Post_Offset_ms, Exp_Charge_Manual_C);
log('Notes       : %s\n', Flash_Notes);
log('Options     : LPCR cap %.2f | Q_max %g C | Min_z_sep %g m | sigma %.0f%% |dE| (floor %.0f%% RMS) | spread starts %d (seed %d)\n', ...
    LPCR_Max_Fraction, Q_max, Min_z_separation, Mill_Error_Fraction*100, Sigma_Floor_Fraction*100, JOINT_Extra_Starts_N, JOINT_Extra_Starts_Seed);

% latlon2local sanity check (IAT should map to ~(27240, 24717) m; the value logged for 6/6/22)
[xI, yI] = latlon2local(IAT_lat, IAT_lon, 0, [28.2955560, -80.9352780, 0]);
log('IAT local x,y = (%.0f, %.0f) m  [expected ~(27240, 24717) from the 6/6/22 logs]\n', xI, yI);
if hypot(xI-27240, yI-24717) > 100
    warning('IAT local coordinates differ from the expected (27240, 24717) m by >100 m: check latlon2local.m.');
    log('  *** WARNING: IAT local coordinates differ from expected by > 100 m ***\n');
end

%% ========================================================================
%  FLASH REFERENCE (sounding heights + radar max-dBZ@-20C point)
%% ========================================================================
ref = flash_reference_data();
if ~isKey(ref, Flash_ID)
    error('flash_reference_data: no entry for Flash_ID "%s". Add one in flash_reference_data() at the bottom of this file.', Flash_ID);
end
R = ref(Flash_ID);
Sounding_0C_Height_m     = R.sounding_0C_m;
Sounding_neg10C_Height_m = R.sounding_neg10C_m;
Sounding_neg20C_Height_m = R.sounding_neg20C_m;
Radar_MaxDBZ_lat         = R.radar_lat;
Radar_MaxDBZ_lon         = R.radar_lon;
if any(isnan([Sounding_0C_Height_m Sounding_neg10C_Height_m Sounding_neg20C_Height_m Radar_MaxDBZ_lat Radar_MaxDBZ_lon]))
    error('flash_reference_data has NaN entries for %s. Fill them in before running.', Flash_ID);
end
log('Sounding    : 0C %.1f | -10C %.1f | -20C %.1f m | radar max-dBZ@-20C (%.6f, %.6f)\n', ...
    Sounding_0C_Height_m, Sounding_neg10C_Height_m, Sounding_neg20C_Height_m, Radar_MaxDBZ_lat, Radar_MaxDBZ_lon);

%% ========================================================================
%  OPTION STRUCTS FOR RUNS 1-4
%% ========================================================================
opts_common = struct( ...
    'Mill_Error_Fraction', Mill_Error_Fraction, 'Sigma_Floor_Fraction', Sigma_Floor_Fraction, ...
    'Q_max', Q_max, 'Q_ratio_max', LPCR_Max_Fraction, 'Min_z_separation', Min_z_separation, ...
    'Lightning_Type', 'CG', 'Domain_Expansion', Domain_Expansion, 'Drop_Zero_DeltaE', true, ...
    'JOINT_Extra_Starts_N', JOINT_Extra_Starts_N, 'JOINT_Extra_Starts_Seed', JOINT_Extra_Starts_Seed, ...
    'log_fid', fid_log, 'Log_Fmincon_Exits', Log_Fmincon_Exits, 'flash_date', Stroke_Time);

% Run 1: fixed z, no xy constraint
opts_run1 = opts_common;
opts_run1.N_z_lo = Fixed_N_z(1);  opts_run1.N_z_hi = Fixed_N_z(2);
opts_run1.P_z_lo = Fixed_P_z(1);  opts_run1.P_z_hi = Fixed_P_z(2);
opts_run1.Use_N_XY_Constraint = false;  opts_run1.Use_P_XY_Constraint = false;

% Run 2: fixed z, IAT +/- R on both regions
opts_run2 = opts_run1;
opts_run2.Use_N_XY_Constraint = true;  opts_run2.N_XY_Center_lat = IAT_lat;  opts_run2.N_XY_Center_lon = IAT_lon;  opts_run2.N_XY_R_max_m = IAT_R_max_m;
opts_run2.Use_P_XY_Constraint = true;  opts_run2.P_XY_Center_lat = IAT_lat;  opts_run2.P_XY_Center_lon = IAT_lon;  opts_run2.P_XY_R_max_m = IAT_R_max_m;

% Run 3: sounding z boxes + IAT +/- R
P_z_lo = max(0, Sounding_0C_Height_m);
P_z_hi = Sounding_neg10C_Height_m - Z_Boundary_Buffer_m;
N_z_lo = Sounding_neg10C_Height_m + Z_Boundary_Buffer_m;
N_z_hi = Sounding_neg20C_Height_m;
gap = N_z_lo - P_z_hi;
if gap < Min_z_separation
    grow_each = (Min_z_separation - gap)/2 + 1;
    N_z_lo = N_z_lo + grow_each;  P_z_hi = P_z_hi - grow_each;
    log('  *** WARNING: sounding z-box gap %.0f m < Min_z_separation; buffer grown by %.0f m each side ***\n', gap, grow_each);
end
opts_run3 = opts_run2;
opts_run3.N_z_lo = N_z_lo;  opts_run3.N_z_hi = N_z_hi;
opts_run3.P_z_lo = P_z_lo;  opts_run3.P_z_hi = P_z_hi;

% Run 4: Run 3 + N-region xy centred on the radar max-dBZ point
opts_run4 = opts_run3;
opts_run4.N_XY_Center_lat = Radar_MaxDBZ_lat;  opts_run4.N_XY_Center_lon = Radar_MaxDBZ_lon;  opts_run4.N_XY_R_max_m = Radar_R_max_m;

run_opts = {opts_run1, opts_run2, opts_run3, opts_run4};
run_name = {'Run 1 (fixed z, xy unlimited)', 'Run 2 (fixed z, IAT xy)', ...
            'Run 3 (sounding z, IAT xy)',    'Run 4 (sounding z, radar N xy)'};
log('Run 3/4 z boxes: N [%.1f, %.1f] m | P [%.1f, %.1f] m\n', N_z_lo, N_z_hi, P_z_lo, P_z_hi);

if ~isempty(Global_RNG_Seed); rng(Global_RNG_Seed); log('Global RNG seeded: %d\n', Global_RNG_Seed); end

%% ========================================================================
%  LOAD THE TWO EFM SAMPLES
%% ========================================================================
if ~isfile(EFM_csv_path); error('EFM CSV not found:\n  %s', EFM_csv_path); end
tol_s  = 1 / EFM_sample_rate_Hz / 2;
t_pre  = Stroke_Time - milliseconds(Pre_Offset_ms);
t_post = Stroke_Time + milliseconds(Post_Offset_ms);
E_pre  = load_efield_ts(EFM_csv_path, Xlsx_timestamp_col, Xlsx_timestamp_fmt, Xlsx_timestamp_tz, t_pre,  tol_s);
E_post = load_efield_ts(EFM_csv_path, Xlsx_timestamp_col, Xlsx_timestamp_fmt, Xlsx_timestamp_tz, t_post, tol_s);
E_pre  = apply_force_exclude(E_pre,  Force_Exclude_Mills, log);
E_post = apply_force_exclude(E_post, Force_Exclude_Mills, log);
log('Pre sample  : %s UTC | Post sample : %s UTC\n', datestr(t_pre,'HH:MM:SS.FFF'), datestr(t_post,'HH:MM:SS.FFF'));

%% ========================================================================
%  RUN THE RETRIEVALS
%% ========================================================================
rows = struct('run',{},'name',{},'m',{},'Q_N',{},'Q_P',{},'Q_total',{},'chi2_red',{}, ...
              'ratio_PN',{},'pct_vs_tower',{},'zN_m',{},'zP_m',{},'xN_m',{},'yN_m',{},'xP_m',{},'yP_m',{});
all_ret = cell(1,4);
for irun = Runs_To_Run
    log('\n################################################################\n');
    log('%s\n', upper(run_name{irun}));
    log('################################################################\n');
    opts = run_opts{irun};
    opts.label = sprintf('%s | pre -%dms post +%dms', run_name{irun}, Pre_Offset_ms, Post_Offset_ms);
    ret = retrieve_charges_standalone(E_pre, E_post, opts);
    all_ret{irun} = ret;

    dN = ret.JOINT_N(1);  dP = ret.JOINT_P(1);  dT = dN + dP;
    pct = (abs(dT) - abs(Exp_Charge_Manual_C)) / abs(Exp_Charge_Manual_C) * 100;
    log('\n%s RESULT: N=%+.4f C  P=%+.4f C  total=%+.4f C | chi2red(m-8)=%.4f (m=%d) | |QP/QN|=%.3f | vs tower %+.1f%%\n', ...
        run_name{irun}, dN, dP, dT, ret.chi_JOINT, ret.n_mills_used, abs(dP)/max(abs(dN),0.01), pct);
    r = numel(rows) + 1;
    rows(r).run = irun;  rows(r).name = run_name{irun};  rows(r).m = ret.n_mills_used;
    rows(r).Q_N = dN;  rows(r).Q_P = dP;  rows(r).Q_total = dT;  rows(r).chi2_red = ret.chi_JOINT;
    rows(r).ratio_PN = abs(dP)/max(abs(dN),0.01);  rows(r).pct_vs_tower = pct;
    rows(r).zN_m = ret.JOINT_N(4);  rows(r).zP_m = ret.JOINT_P(4);
    rows(r).xN_m = ret.JOINT_N(2);  rows(r).yN_m = ret.JOINT_N(3);
    rows(r).xP_m = ret.JOINT_P(2);  rows(r).yP_m = ret.JOINT_P(3);
end

%% ========================================================================
%  SUMMARY TABLE (log + CSV + MAT)
%% ========================================================================
log('\n================================================================\n');
log('SUMMARY  %s  | pre -%d ms, post +%d ms | tower %+.3f C | percent = (|retrieved|-|tower|)/|tower|\n', ...
    Flash_ID, Pre_Offset_ms, Post_Offset_ms, Exp_Charge_Manual_C);
log('================================================================\n');
log('  Run |  m |   Q_N (C) |   Q_P (C) | total (C) | chi2red (m-8) | |QP/QN| | vs tower |  z_N (m) |  z_P (m)\n');
for r = 1:numel(rows)
    log('  %3d | %2d | %9.3f | %9.3f | %9.3f | %13.3f | %7.3f | %+7.1f%% | %8.0f | %8.0f\n', rows(r).run, rows(r).m, ...
        rows(r).Q_N, rows(r).Q_P, rows(r).Q_total, rows(r).chi2_red, rows(r).ratio_PN, rows(r).pct_vs_tower, rows(r).zN_m, rows(r).zP_m);
end
log('\nChecks: chi2red is on DOF = m-8.  A box-edge pin (z_N/z_P on a z-box bound, Q_N at -Q_max, |Q_P|/|Q_N| at the cap) means the solution is\n');
log('constraint-limited, not a free minimum: report it as such.  Run 3 and Run 4 are identical when the radar xy box does not change the optimum.\n');

T = struct2table(rows);
T.Flash_ID = repmat({Flash_ID}, height(T), 1);
T.pre_ms   = repmat(Pre_Offset_ms,  height(T), 1);
T.post_ms  = repmat(Post_Offset_ms, height(T), 1);
T.tower_C  = repmat(Exp_Charge_Manual_C, height(T), 1);
writetable(T, [base_name '_summary.csv']);
save([base_name '_results.mat'], 'rows', 'all_ret', 'T', 'Flash_ID', 'Stroke_Time', 'Pre_Offset_ms', 'Post_Offset_ms', ...
     'Exp_Charge_Manual_C', 'opts_common', 'run_opts', 'EFM_csv_path');
log('\nRun completed : %s\n', datestr(now,'yyyy-mm-dd_HH-MM-SS'));
log('Log     : %s\nSummary : %s\nMAT     : %s\n', log_fname, [base_name '_summary.csv'], [base_name '_results.mat']);
if fid_log ~= 1; fclose(fid_log); end
disp(T(:, {'run','m','Q_N','Q_P','Q_total','chi2_red','pct_vs_tower'}));

%% ========================================================================
%%  LOCAL FUNCTIONS
%% ========================================================================
function ref = flash_reference_data()
%FLASH_REFERENCE_DATA  Per-flash sounding heights (0, -10, -20 C) and radar max-dBZ@-20C lat/lon.
%  Source: KSC_Strike_Data.xlsx (Overview sheet; each flash sheet, cells C3/D3); -10C heights from
%  sounding_freezing_levels.py.  Values as of 2026-10-08, copied from the v3 NoSweep scripts.
%  Add a row for every new flash; a NaN triggers a hard error rather than a silently wrong bound.
    ref = containers.Map();
    ref('KSC_20180809_F1') = struct('sounding_0C_m',4635.5,'sounding_neg10C_m',6417.7,'sounding_neg20C_m',8011.9,'radar_lat',28.506996,'radar_lon',-80.658806);
    ref('KSC_20190726_F1') = struct('sounding_0C_m',4488.9,'sounding_neg10C_m',6583.7,'sounding_neg20C_m',8171.5,'radar_lat',28.492687,'radar_lon',-80.672424);
    ref('KSC_20220606_F1') = struct('sounding_0C_m',4595.4,'sounding_neg10C_m',6183.1,'sounding_neg20C_m',7716.3,'radar_lat',28.479893,'radar_lon',-80.662582);
    ref('KSC_20220618_F1') = struct('sounding_0C_m',4191.0,'sounding_neg10C_m',6272.5,'sounding_neg20C_m',7888.2,'radar_lat',28.499657,'radar_lon',-80.664207);
    ref('KSC_20230620_F1') = struct('sounding_0C_m',4053.8,'sounding_neg10C_m',5898.8,'sounding_neg20C_m',7566.2,'radar_lat',28.520435,'radar_lon',-80.616631);
    ref('KSC_20230620_F2') = struct('sounding_0C_m',4053.8,'sounding_neg10C_m',5898.8,'sounding_neg20C_m',7566.2,'radar_lat',28.530115,'radar_lon',-80.674919);
    ref('KSC_20230808_F1') = struct('sounding_0C_m',5038.2,'sounding_neg10C_m',6957.4,'sounding_neg20C_m',8346.8,'radar_lat',28.521620,'radar_lon',-80.645462);
    ref('KSC_20230808_F2') = struct('sounding_0C_m',5038.2,'sounding_neg10C_m',6957.4,'sounding_neg20C_m',8346.8,'radar_lat',28.521620,'radar_lon',-80.645462);
    ref('KSC_20260811_F1') = struct('sounding_0C_m',5037.2,'sounding_neg10C_m',6604.0,'sounding_neg20C_m',8197.5,'radar_lat',28.521301,'radar_lon',-80.681541);
    ref('KSC_20260905_F1') = struct('sounding_0C_m',4824.0,'sounding_neg10C_m',6620.3,'sounding_neg20C_m',8389.0,'radar_lat',28.510958,'radar_lon',-80.650551);
end

function E = apply_force_exclude(E, Force_Exclude_Mills, log)
    if isempty(Force_Exclude_Mills) || ~isstruct(E); return; end
    for fm_ex = Force_Exclude_Mills(:)'
        mask = (E.fm_number == fm_ex);
        if any(mask)
            E.efield_vm(mask) = NaN;
            log('  [FORCE EXCLUDE] FM%02d nulled to NaN\n', fm_ex);
        end
    end
end

function log_write(fid, fmt, varargin)
    msg = sprintf(fmt, varargin{:}); fprintf('%s', msg);
    if fid ~= 1; fprintf(fid, '%s', msg); end
end

function E = load_efield_ts(csv_path, ts_col, ts_fmt, ts_tz, target_dt, time_tol_s)
%LOAD_EFIELD_TS  Return {fm_number, efield_vm} for the EFM sample nearest target_dt (within time_tol_s).
%  CSV: one 'Timestamp' column plus one column per mill named FM01, FM02, ... (V/m).
    opts_csv = detectImportOptions(csv_path, 'NumHeaderLines', 0);
    opts_csv = setvartype(opts_csv, ts_col, 'char');
    other_vars = opts_csv.VariableNames(~strcmpi(opts_csv.VariableNames, ts_col));
    if ~isempty(other_vars); opts_csv = setvartype(opts_csv, other_vars, 'double'); end
    if isprop(opts_csv, 'VariableNamingRule'); opts_csv.VariableNamingRule = 'preserve'; end
    raw = readtable(csv_path, opts_csv);

    col_names  = raw.Properties.VariableNames;
    ts_col_idx = find(strcmpi(col_names, ts_col), 1);
    if isempty(ts_col_idx); error('load_efield_ts: timestamp column "%s" not found.', ts_col); end

    ts_vec = parse_timestamps_local(raw{:, ts_col_idx}, ts_fmt, ts_tz);
    if isempty(target_dt.TimeZone); target_dt.TimeZone = ts_tz; end
    [min_off, best_row] = min(abs(seconds(ts_vec - target_dt)));
    if min_off > time_tol_s
        error('load_efield_ts: no sample within %.1f ms of target %s (closest %.1f ms away).', ...
            time_tol_s*1000, datestr(target_dt,'yyyy-mm-dd HH:MM:SS.FFF'), min_off*1000);
    end

    data_idx = setdiff(1:numel(col_names), ts_col_idx);
    fm_nums = zeros(1, numel(data_idx));  ef_vals = zeros(1, numel(data_idx));  valid = true(1, numel(data_idx));
    for ci = 1:numel(data_idx)
        fm_num = str2double(regexprep(col_names{data_idx(ci)}, '[Ff][Mm]', ''));
        if isnan(fm_num) || fm_num < 1 || fm_num > 35; valid(ci) = false; continue; end
        fm_nums(ci) = fm_num;
        val = raw{best_row, data_idx(ci)};
        if iscell(val); val = val{1}; end
        ef_vals(ci) = double(val);
    end
    E = struct('fm_number', fm_nums(valid), 'efield_vm', ef_vals(valid));
end

function ts = parse_timestamps_local(ts_raw, fmt, tz)
    if isdatetime(ts_raw)
        ts = ts_raw;
        if isempty(ts.TimeZone); ts.TimeZone = tz; end
    elseif isnumeric(ts_raw)
        ts = datetime(1899,12,30,'TimeZone',tz) + days(ts_raw);
    elseif iscell(ts_raw) || isstring(ts_raw)
        ts_cell = cellstr(ts_raw);
        try
            ts = datetime(ts_cell, 'InputFormat', fmt, 'TimeZone', tz);
        catch
            ts = datetime(ts_cell, 'TimeZone', tz);
        end
    else
        error('parse_timestamps_local: unrecognised timestamp type: %s', class(ts_raw));
    end
    ts = ts(:);
end
