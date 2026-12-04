function s = fmincon_exit_summary(ef)
%FMINCON_EXIT_SUMMARY  One-line summary of a vector of fmincon exit flags.
    n_conv = sum(ef>=1 & ef<=5);  n_lim = sum(ef==0);
    n_bad  = sum(ef<0 | isnan(ef));
    s = sprintf('%d converged on tolerance | %d hit iteration/evaluation limit | %d infeasible/failed (of %d)', ...
                n_conv, n_lim, n_bad, numel(ef));
end
