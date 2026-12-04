function r = fmincon_reason(ef, it, maxit, fe, maxfe)
%FMINCON_REASON  Plain-language reason for an fmincon exit flag.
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
