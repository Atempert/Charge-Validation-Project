function t = ternary_str(c, a, b)
%TERNARY_STR  Return a if c else b (string helper for log lines).
    if c; t = a; else; t = b; end
end
