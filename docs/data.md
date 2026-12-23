# Field data and MATLAB guide

## Recreate the matches

The repository runs in demo mode without MATLAB. To reproduce the field analysis, supply the original local ABS-Darwin v1 files. Do not substitute a different time series and assume the scores will agree.

From MATLAB R2026a, set the current folder to the project root. The paths below are examples. The observations path ends at the parent of 01_carbonate_system_oxygen. The output path ends at the parent of diags.

```matlab
setenv('ABS_OBS','/path/to/Observation')
setenv('ABS_OUTPUT','/path/to/output')
setenv('ABS_INPUT','/path/to/v1/input')
prepare_dic
```

In the local copy, run `run('private/local_paths.m')` from the project root first to configure the original Mac paths instead. Keep the external drive mounted when rebuilding matches. If private/matched.csv exists, skip this step to train without the drive.

- **ABS_OUTPUT** contains XC, YC, RC, RF, DRF and hFacC MDS pairs. The diags subdirectory holds the state_3d_set1, tracers_3d_a and tracers_3d_b metadata and binaries. The DIC lookup uses the tracer registry and data.ptracers. The model grid is 416 × 896 × 70.
- **ABS_INPUT** contains model configuration including data, data.cal, data.ptracers and data.diagnostics. The run used a 120 s time step and a reference density of 1028.90 kg/m³.
- **ABS_OBS** contains the local GLODAPv3 Pacific subset in 01_carbonate_system_oxygen/GLODAPv3/GLODAPv3_ABS_subset.csv, the ASPIRE inventory CSV in ASPIRE_carbon_budget_Yager2016 and the compiled Palmer_LTER CSV plus EML metadata. Keep the original source folder names. The source registry in prepare_dic.m gives exact files.

## How a bottle becomes a training row

1. Read GLODAPv3 tco2, accept flags 2 or 6 and require tco2qc equal to 1 when present. The unit is µmol/kg. Multiply by 1028.90 and divide by 1000 to obtain mmol/m³ using the model reference density. This constant-density convention is an assumption. The derived tco2calc column is not the target.
2. Use January–March observations and the model diagnostic timeInterval midpoints from 1992–1996. Exclude windows shorter than 20 days. Of 56 model periods, 16 are short across all seasons. The ten accepted summer windows have February or March midpoints, two per year. Average the accepted model windows equally. The result is a climatology, not a date-specific prediction.
3. Match to the nearest open-ocean column within 10 km. Reject paths crossing land or ice using the validation script's sampled path check. Interpolate between wet-cell centres with partial-cell geometry. Use the nearest endpoint inside the water column and reject depths below the model floor.
4. MATLAB exports all 1,368 matches at 94 stations in private/matched.csv and draws private/domain.png. Its all-source raw RMSE is 19.7924 and its bias is +10.3731. Those are descriptive statistics, not the test score.
5. GLODAPv3 supplied 1,357 matches from six cruises (1992–2017). Of 16,316 source rows, 9,482 lacked a value, 3,689 fell outside the season, 1,776 were outside the domain and 12 were below the model floor. ASPIRE supplied 11 matches at two stations. The local reader assumes ASPIRE units, so those rows are excluded from ML. Palmer contributed zero usable DIC rows in this run. That result describes this loader and file only.
6. The remaining 92 stations occupy 88 model columns. The station label includes cruise and cast information. Four columns each have two labels. Keep labels sharing a column together. Source, time, cruise, station, row identifiers, model indices and observed DIC are excluded from the five inputs.

## Train and check

In the project terminal with the Python environment active

```bash
DIC_MODE=real MPLBACKEND=Agg python lesson.py
```

Then run `verify_dic` in MATLAB from the project root. It reads the predictions and checks all five metrics for each of the four methods within 1e-7. This checks metric arithmetic. It does not independently verify the physical model or its boundary conditions.

Outputs live in private/real. The checkpoint network.pt stores the 241 fitted weights and biases, feature order, scaler parameters and selected epoch. test_predictions.csv includes observed values and the four predictions. A new run replaces the output for that mode. The frozen reference tables in results are separate.

## Limitations and attribution

There are 446 January, 587 February and 324 March observations. No trend adjustment was applied. Spatial position may proxy for cruise date. Deep samples and individual cruises are unevenly represented. The two southern ASPIRE sites are absent from the learning experiment. The exercise offers no direct validation under ice shelves. To strengthen the study, repeat it on whole unseen cruises, test sensitivity to observation year and compare February–March only.

Source projects include GLODAPv3 (Pacific regional bottle product), ASPIRE (BCO-DMO 1001499, Yager et al.) and Palmer LTER (knb-lter-pal.311.2). Use each archive's current citation and data terms, including cruise acknowledgments. No license to redistribute the original datasets is implied. The MATLAB adapter retains supporting functions from Ashfaq Ahmed's ABS-Darwin validation code and selects only DIC. It reads each required 3-D record contiguously to reduce external-drive seeks.
