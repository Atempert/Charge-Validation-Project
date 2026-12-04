# Changelog

## Unreleased
Changed (refactor only; no numerical or behavioural change)
- Driver local functions moved verbatim into `src/`: `flash_reference_data`, `load_efield_ts`, `apply_force_exclude`, `log_write`, `parse_timestamps` (renamed from `parse_timestamps_local`).
- `checks/run_KSC_Run2_LegacyCheck_20220606.m` no longer carries its own copy of those functions (they were identical to the driver's).
- `src/latlon2local.m` added: self-contained WGS84 -> ENU rebuild of the original built-in; reproduces IAT (27240, 24717) m and radar point (26703, 20459) m to <1 m.

Verified
- 2026-12-04 MATLAB run of the refactored driver (6/6/22 F1, pre -40 / post +40): Runs 3/4 reproduce -6.8145 C, chi2red 2.4509, m=29. Runs 1/2 baseline stored in README 5.2 (-5.2896 C, chi2red 1.6060, ratio cap binding).

Pending verification: legacy Run 2 check after this refactor.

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
