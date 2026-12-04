# Changelog

## v1.0.4 (2026-12-04)
Changed (no change to results at the default settings; Q_max = 100 C)
- `src/eps0.m` added: single source for the vacuum permittivity, kept at exactly 8.854e-12 (was a literal in six files: `Charge_Solver_OFM`, `OFM_residual_solver`, `EFM_E_Values_1_charge`, `EFM_E_Values_2_charges`, `polish_P_region`, `fast_linear_ls`). The CODATA value (8.8541878128e-12, ~2e-5 relative difference) is NOT adopted; that would be a separate breaking change.
- OFM acceptance tests (`Charge_Solver_OFM`, `OFM_residual_solver`) now use `Q_max` instead of a hard-coded `|Q| <= 100 C`; `Charge_Solver_OFM` and `OFM_residual_solver` take `Qm` as a new last argument. `run_OFM_stages` passes `cfg.Q_max` and its failure-diagnostic log lines print `Q_max` (`%g`; prints `100` by default, so default logs are unchanged). A non-default `Q_max` is now honoured by OFM (previously only DR/JOINT bounds used it).
- Checked without MATLAB: all files parse; call arities match.
Verified (2026-12-04, MATLAB, ZIP checkout of the branch; version logged as `v1.0.3+unreleased`)
- 6/6/22 F1 Runs 1-4 and the legacy Run 2 check: logs line-for-line identical to the v1.0.3 runs (every fmincon iteration/feval count and exit flag), apart from timestamps, paths and the version line. Runs 1/2 -5.2896 C, chi2red 1.6060; Runs 3/4 -6.8145 C, chi2red 2.4509 (m=29); legacy Run 2 N -20.163, P +8.913, total -11.250 C, chi2red 1.803.

## v1.0.3 (2026-12-04)
Changed (refactor only; no numerical change; DR deliberately extracted unchanged)
- `retrieve_charges_standalone.m` (636 -> ~170 lines) now only validates arguments, sets up the log and calls five new stage files in order: `parse_retrieval_options` -> `cfg`, `build_retrieval_problem` -> `prob`, `run_OFM_stages` -> `ofm`, `run_DR_stage` -> `dr`, `run_JOINT_stage` -> `jt`. Each stage body is the original code verbatim; the only additions are an explicit unpack of the settings/data it reads at the top and a pack of its results at the end. Log output order and text unchanged.
- Checked without MATLAB: stage bodies byte-identical to the original line ranges; no undefined variables in any new file; every struct field read is produced; all files parse (tree-sitter MATLAB grammar). 
Verified (2026-12-04, MATLAB, ZIP checkout of the branch; version logged as `v1.0.2+unreleased` via the CHANGELOG fallback)
- 6/6/22 F1 Runs 1-4 and the legacy Run 2 check: logs are line-for-line identical to the pre-extraction runs (including every fmincon iteration/feval count and exit flag), apart from timestamps, paths and the version line; summary CSVs identical. The `+unreleased` fallback behaved as designed.

## v1.0.2 (2026-12-04)
Changed (refactor only; no numerical change)
- `src/retrieve_charges_standalone.m` split: its 17 local helper functions moved verbatim into one file each in `src/` (`parse_mill_input`, `get_opt`, `ksc_mill_registry`, `Kernel_Constructor`, `Charge_Solver_OFM`, `OFM_residual_solver`, `fast_linear_ls`, `polish_P_region`, `DR_chi_square`, `spread_starts_JOINT`, `EFM_E_Values_1_charge`, `EFM_E_Values_2_charges`, `compute_chi_square`, `log_fmincon_exit`, `fmincon_reason`, `fmincon_exit_summary`, `ternary_str`). Main function body (lines 1-636) is byte-identical. One-line help text added to most; bodies unchanged.
- The retrieval's private copy of `log_write` removed; it now uses `src/log_write.m` (same code).

Added (no change to retrieval or numerical results)
- `src/get_repo_version.m`: results-log header now records the repo version (`git describe --tags --always --dirty`, e.g. `v1.0.1` or `v1.0.1-3-gabc1234-dirty`; on a ZIP download falls back to the newest CHANGELOG heading, flagged "no git info"). Also stored as `Repo_Version` in the MAT file and a `repo_version` column in the summary CSV. Replaces the hard-coded "repo v1.0.0" string in the driver and legacy check. In the no-git fallback, an "Unreleased" heading above the newest version appends `+unreleased`, so post-tag code is not reported as the tag.

Verified (2026-12-04, MATLAB, ZIP checkout so version logged via the CHANGELOG fallback)
- 6/6/22 F1 (pre -40 / post +40): Runs 1-4 summary values identical to the pre-split run (Runs 1/2 -5.2896 C, chi2red 1.6060; Runs 3/4 -6.8145 C, chi2red 2.4509; m=29).
- Legacy Run 2 check: N -20.163 C, P +8.913 C, total -11.250 C, chi2red 1.803 (unchanged).

## v1.0.1 (2026-12-04)
Changed (refactor only; no numerical or behavioural change)
- Driver local functions moved verbatim into `src/`: `flash_reference_data`, `load_efield_ts`, `apply_force_exclude`, `log_write`, `parse_timestamps` (renamed from `parse_timestamps_local`).
- `checks/run_KSC_Run2_LegacyCheck_20220606.m` no longer carries its own copy of those functions (they were identical to the driver's).
- `src/latlon2local.m` added: self-contained WGS84 -> ENU rebuild of the original built-in; reproduces IAT (27240, 24717) m and radar point (26703, 20459) m to <1 m.

Verified
- 2026-12-04 MATLAB run of the refactored driver (6/6/22 F1, pre -40 / post +40): Runs 3/4 reproduce -6.8145 C, chi2red 2.4509, m=29. Runs 1/2 baseline stored in README 5.2 (-5.2896 C, chi2red 1.6060, ratio cap binding).
- 2026-12-04 legacy Run 2 check on the refactored code (pre -200 / post +40, cap 4.0, no spread starts): N -20.163 C, P +8.913 C, total -11.250 C, chi2red 1.803, m=29 -- matches the 2026-09-23 target. Pins: z_P = 1000 m (P box lower bound); ratio cap not binding (0.442).

## v1.0.0 (2026-12-04)
First repository version. Consolidates the `v3 NoSweep` scripts (2026-10 to 2026-11).

Added
- `run_KSC_Runs1to4.m`: single-flash driver for Runs 1-4 (JOINT reported, chi2 DOF = m-8), writes log, summary CSV, MAT. No sweeps or sensitivity blocks.
- Per-flash reference table (`flash_reference_data`) for 10 flashes; `latlon2local` sanity check (IAT local x,y).
- Optional `Global_RNG_Seed` for reproducible OFM random attempts (default unseeded, as in all earlier logs).

Changed (`src/retrieve_charges_standalone.m`; retrieval logic unchanged)
- `Q_ratio_max`, `N_z_lo/hi`, `P_z_lo/hi` are now REQUIRED options (error if missing); previously silent legacy defaults (Q_ratio 4.0, P z 8000-14000 m).
- Defaults now match the study: `Q_max` 100, `Lightning_Type` 'CG', `Domain_Expansion` 2.0, `Drop_Zero_DeltaE` true, IAT lat/lon from the DMS values.
- Error if `latlon2local.m` is not on the path (the old header wrongly said no external files were needed).
- Header rewritten; "chi²" characters replaced by "chi2" in log text; no change to numerical results.

Verified
- 2026-12-04 first run on MATLAB: Runs 3/4 for 6/6/22 F1 (pre -40, post +40) match the 2026-11-23 log (-6.8145 C, chi2red 2.4509, m=29). Runs 1/2 baseline stored in README 5.2.

- 2026-12-04 legacy Run 2 check (checks/run_KSC_Run2_LegacyCheck_20220606.m) reproduces the 2026-09-23 log exactly. Run 2 fixed boxes and error model confirmed; Run 1 still unconfirmed.

Known open items
- Run 1 settings unconfirmed (no legacy log); Run 2 confirmed (ratio cap not binding in the check).
- Radar N-region radius (15 km) is a placeholder.
