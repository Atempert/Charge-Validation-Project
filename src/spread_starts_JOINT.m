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
