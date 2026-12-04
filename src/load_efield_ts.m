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

    ts_vec = parse_timestamps(raw{:, ts_col_idx}, ts_fmt, ts_tz);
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
