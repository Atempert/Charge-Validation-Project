function cfg = parse_retrieval_options(opts)
%PARSE_RETRIEVAL_OPTIONS  Check dependencies, require the science options, apply defaults.
%  Body moved verbatim from retrieve_charges_standalone.m (options block).  Returns every
%  setting as a field of cfg; see retrieve_charges_standalone.m for the option list.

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


%% Pack settings into cfg
cfg.Domain_Expansion = Domain_Expansion;
cfg.Drop_Zero_DeltaE = Drop_Zero_DeltaE;
cfg.JOINT_Extra_Starts_N = JOINT_Extra_Starts_N;
cfg.JOINT_Extra_Starts_Seed = JOINT_Extra_Starts_Seed;
cfg.Lightning_Type = Lightning_Type;
cfg.Log_Fmincon_Exits = Log_Fmincon_Exits;
cfg.Mill_Error_Fraction = Mill_Error_Fraction;
cfg.Min_z_separation = Min_z_separation;
cfg.N_XY_Center_lat = N_XY_Center_lat;
cfg.N_XY_Center_lon = N_XY_Center_lon;
cfg.N_XY_R_max_m = N_XY_R_max_m;
cfg.N_z_hi = N_z_hi;
cfg.N_z_lo = N_z_lo;
cfg.P_z_hi = P_z_hi;
cfg.P_z_lo = P_z_lo;
cfg.P_XY_Center_lat = P_XY_Center_lat;
cfg.P_XY_Center_lon = P_XY_Center_lon;
cfg.P_XY_R_max_m = P_XY_R_max_m;
cfg.Q_max = Q_max;
cfg.Q_ratio_max = Q_ratio_max;
cfg.Sigma_Floor_Fraction = Sigma_Floor_Fraction;
cfg.Use_N_XY_Constraint = Use_N_XY_Constraint;
cfg.Use_P_XY_Constraint = Use_P_XY_Constraint;
cfg.flash_date = flash_date;
cfg.label = label;
cfg.log_fid = log_fid;
cfg.OFM_Only = OFM_Only;
end
