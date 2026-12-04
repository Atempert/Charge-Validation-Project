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
