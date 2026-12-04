function v = get_repo_version(repo_root)
%GET_REPO_VERSION  Version string for the results-log header (traceability, README section 7).
%
%  v = get_repo_version(repo_root)
%
%  1) git checkout:  output of `git describe --tags --always --dirty`
%       e.g. 'v1.0.1' (exactly on a tag), 'v1.0.1-3-gabc1234' (3 commits after it),
%       '...-dirty' if tracked files have uncommitted changes.
%  2) no git (e.g. GitHub ZIP download) or git not on the path:
%       newest version heading in CHANGELOG.md, flagged 'no git info'
%       (e.g. 'v1.0.1+unreleased (CHANGELOG, no git info)' if an Unreleased section sits above it).
%  3) neither available: 'unknown'.
%  Never errors: a failed lookup must not stop a run.

    v = 'unknown';
    try
        [status, out] = system(sprintf('git -C "%s" describe --tags --always --dirty', repo_root));
        out = strtrim(out);
        if status == 0 && ~isempty(out) && ~contains(out, newline)
            v = out;
            return
        end
    catch
    end
    try
        txt = fileread(fullfile(repo_root, 'CHANGELOG.md'));
        tok = regexp(txt, '^##\s+(v\d[^\s]*)', 'tokens', 'once', 'lineanchors');
        if ~isempty(tok)
            v = tok{1};
            % An "## Unreleased" heading ABOVE the newest version means the code is past that tag.
            first = regexp(txt, '^##\s+(\S+)', 'tokens', 'once', 'lineanchors');
            if ~isempty(first) && strcmpi(first{1}, 'Unreleased')
                v = [v '+unreleased'];
            end
            v = sprintf('%s (CHANGELOG, no git info)', v);
        end
    catch
    end
end
