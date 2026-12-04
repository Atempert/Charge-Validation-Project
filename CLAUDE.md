# Notes for Claude Code sessions

Project: validate the Koshak et al. (2007) two-charge EFM retrieval against KSC IAT tower charge. Work is intended for publication.

Conventions
- JOINT (8 parameters, chi2 DOF = m-8) is the reported solution; DR (DOF m-4) is a seed only.
- Percent convention: (|retrieved| - |tower|)/|tower|; negative = underestimate.
- Say "non-uniqueness" (not "ill-posedness"); "CCSFS" (not "CCAFS").
- No LDAR code or mentions in this repository.
- Only MATLAB-produced plots go in the results log; Python plots are for meetings.
- Do not change retrieval defaults, constraints, error model or chi2 DOF without a CHANGELOG entry and a re-run of the regression case (README 5.2).
- Complete paste-ready scripts, one flash per run, settings block at the top, placeholders flagged (*** FIX ***, NaN).
- MATLAB is not available in the Claude sandbox: code changes are syntax/logic-checked only; Alex runs them.
