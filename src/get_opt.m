function val=get_opt(opts,field,default)
%GET_OPT  Return opts.(field) if present, else the default.
    if isfield(opts,field); val=opts.(field); else; val=default; end
end
