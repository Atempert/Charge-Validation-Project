function ts = parse_timestamps(ts_raw, fmt, tz)
%PARSE_TIMESTAMPS  Convert a CSV timestamp column (datetime, Excel serial, or text) to a UTC datetime column vector.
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
        error('parse_timestamps: unrecognised timestamp type: %s', class(ts_raw));
    end
    ts = ts(:);
end
