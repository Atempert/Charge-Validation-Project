function log_write(fid, fmt, varargin)
%LOG_WRITE  sprintf-style message to the console and, if fid ~= 1, to the log file fid.
    msg = sprintf(fmt, varargin{:}); fprintf('%s', msg);
    if fid ~= 1; fprintf(fid, '%s', msg); end
end
