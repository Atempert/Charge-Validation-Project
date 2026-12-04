function [fm_nums, ef_vals] = parse_mill_input(mill_data, log_fn)
%PARSE_MILL_INPUT  Parse a before/after snapshot (struct, 34/31/30-element vector, or table) into FM numbers and E values (V/m).
    CURRENT_31=[1,2,4,5,6,7,8,9,10,11,12,14,15,16,17,18,19,20,21,22,...
                24,25,26,27,28,29,30,31,32,34,35];
    CURRENT_30=[1,2,4,5,6,7,8,9,10,11,12,14,15,16,17,18,19,20,21,22,...
                24,25,26,27,28,29,30,31,32,34];
    if isstruct(mill_data)
        if ~isfield(mill_data,'fm_number')||~isfield(mill_data,'efield_vm')
            error('Struct input must have fields ''fm_number'' and ''efield_vm''.');
        end
        fm_nums=double(mill_data.fm_number(:)); ef_vals=double(mill_data.efield_vm(:));
        if numel(fm_nums)~=numel(ef_vals)
            error('fm_number and efield_vm must have the same length.');
        end
        log_fn('  Input: struct (%d entries)\n',numel(fm_nums));
    elseif isnumeric(mill_data)
        n=numel(mill_data);
        if n==34
            reg_tmp = ksc_mill_registry();
            fm_nums = double(reg_tmp.fm_number);
            ef_vals = double(mill_data(:));
            log_fn('  Input: 34-element FM-indexed vector (FM01-FM35, no FM03)\n');
        elseif n==31
            fm_nums=CURRENT_31(:); ef_vals=double(mill_data(:));
            log_fn('  Input: 31-element legacy positional vector (post-2021 active set)\n');
        elseif n==30
            fm_nums=CURRENT_30(:); ef_vals=double(mill_data(:));
            log_fn('  Input: 30-element legacy positional vector (2020-2021 active set)\n');
        else
            error(['Numeric input: expected 34 (FM-indexed), 31 (post-2021), or 30 (2020-2021). '...
                   'Got %d. Use struct format {fm_number, efield_vm} for other configurations.'],n);
        end
    elseif istable(mill_data)
        cn=lower(mill_data.Properties.VariableNames);
        fc=find(contains(cn,{'fm','mill','number'}),1);
        ec=find(contains(cn,{'efield','e_field','field','vm','v/m'}),1);
        if isempty(fc)||isempty(ec)
            error('Table must have a mill-number column and an E-field column.');
        end
        fr=mill_data{:,fc};
        if iscell(fr)||isstring(fr)
            fm_nums=zeros(numel(fr),1);
            for k=1:numel(fr); s=regexprep(char(fr(k)),'[Ff][Mm]',''); fm_nums(k)=str2double(s); end
        else; fm_nums=double(fr(:)); end
        ef_vals=double(mill_data{:,ec});
        log_fn('  Input: table (%d rows)\n',height(mill_data));
    else
        error('mill_data must be a struct, numeric vector, or table.');
    end
    bad = fm_nums<1 | fm_nums>35 | ~isfinite(fm_nums);
    if any(bad)
        log_fn('  [WARN] %d entries with FM number out of range (1-35) - removed\n',sum(bad));
        fm_nums(bad)=[]; ef_vals(bad)=[];
    end
    fm03 = fm_nums==3;
    if any(fm03)
        log_fn('  [WARN] FM03 does not exist in the KSC-ER network - entry removed\n');
        fm_nums(fm03)=[]; ef_vals(fm03)=[];
    end
end
