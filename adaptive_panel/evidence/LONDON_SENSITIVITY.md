# London post hoc sensitivity: device-specific conversion

This diagnostic is **post hoc**, motivated by seeing the locked London results and large input offsets. It cannot replace the locked raw-voltage analysis. It is frozen here before fitting this alternative. Do not optimize the choice of conversion. Use the identical sites, halves, complete-case rows, windows, training standardization, baseline, penalty and score definitions in LONDON_PROTOCOL.md; check that the baseline MSE, unit dates and counts agree. Report both directions alongside the raw variant. All four comparisons concern **one** two-site network.

## Inputs and computation

Keep each site's unchanged baseline: raw low-cost NO₂ channel, temperature T in °C, and relative humidity. Replace the two raw auxiliary voltage features by a *single* NO₂ estimate computed at native node timestamps before averaging. This requires known site-specific calibration constants, but no station readings. The [published companion paper](https://doi.org/10.3390/s26206441), Table A6, reports (working zero mV, auxiliary zero mV, signed sensitivity mV/ppb): (230,233,+0.288) for node 3 and (247,245,−0.303) for node 5. Use the **magnitude** of sensitivity, matching the authors' documented conversion convention. Interpolate the correction factor linearly from temperatures −30 to 50°C at 10°C steps with values [1.3,1.3,1.3,1.3,1.0,0.6,0.4,0.2,−1.5], clamping to the endpoints. With OP1,OP2 in volts, compute

    z = ((1000 OP1 − working_zero) − factor(T) (1000 OP2 − auxiliary_zero))
        × 46.0055 × 101325 × 0.001 / (|sensitivity| × 8.314 × (273.15+T)).

Retain negative estimates. Formula and numerical constants checked against the authors' [open calibration materials](https://github.com/AndresMercad0/qm-airquality-network-calibration/tree/bb4e3fb98393af6bd6547790dcf540c67d484d8f/pipeline) (config.py, config_node3.py, config_node5.py, s2_convert_alphasense.py; [archive](https://doi.org/10.5281/zenodo.22850320)), which cite Alphasense AAN 803-05, Algorithm 1. This is a new implementation of the transformation alone, **not** the paper's complete quality-control, calibration or transfer procedure and not a claim of independent metrological certification. No alternative sign conventions or target intercepts are searched.

## Interpretation

For each of the raw voltage channels and the transformed estimate, report the number of retained target blocks outside its source minimum–maximum interval, plus target minus source mean in source population SD. These are retrospective diagnostics, not a decision rule. Device calibration sheets, features, sites, season, case selection and time offsets limit causal interpretation. A changed sign demonstrates sensitivity of the specific transported pair; it cannot distinguish physical causes. See the parent protocol for source and licensing information.
