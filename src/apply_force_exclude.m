function E = apply_force_exclude(E, Force_Exclude_Mills, log)
%APPLY_FORCE_EXCLUDE  Null the listed mills (FM numbers) to NaN in an {fm_number, efield_vm} struct; logs each use.
    if isempty(Force_Exclude_Mills) || ~isstruct(E); return; end
    for fm_ex = Force_Exclude_Mills(:)'
        mask = (E.fm_number == fm_ex);
        if any(mask)
            E.efield_vm(mask) = NaN;
            log('  [FORCE EXCLUDE] FM%02d nulled to NaN\n', fm_ex);
        end
    end
end
