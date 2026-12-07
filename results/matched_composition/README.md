# Full locked matched-composition experiment (2026-12-08)

Protocol: f788a070ea539ab1d7ec9238df2a921157f706c1. Primary result: 4d1164582d3efce66669eddfe205fe7e303544a9. Sole active topic unchanged; no claim of industrial generality or Q2 readiness.

Completed the remaining 272 train/validation/sampling tasks after the 72 primary tasks: 344/344 tasks, 6,880 model/preprocessing/gas comparisons, 35,680 per-unit scores, 1,280/1,280 complete groups. The archive hash was reverified; causal feature caches from the earlier verified run were reused, not independently rebuilt this turn. No target-dependent selection. Every comparison retained. 3,199 source-positive comparisons: 2,489 reversals and 710 retained. 311 groups with at least one source-positive target-positive and one source-positive target-negative composition. All counts are descriptive and correlated. The zero switch count at maximum k is forced by there being only one training composition.

## Descriptive findings

- Both sampling schemes retain composition sensitivity: shared switching groups BC k2=2; CB k2=59, k3=43, k4=36. Counts across k are not directly comparable because the number of available subsets changes.
- Of 2,489 reversals, 1,638 have AT<=0 and 851 have AT>0 but QT>2AT; a fixed half correction rescues 471 of the latter and none of the former. This is a target-label-based diagnostic, not a deployment predictor. D(alpha)=2alpha A-alpha^2 Q; no strictly positive alpha can improve risk if A<=0. If A>0 and Q>0, the strict positive-gain range is 0<alpha<2A/Q. These are elementary algebra, not novel theorems.
- Nested training-set edges with both source gains positive: adding one heat may reverse target signs in either direction. Example CB equal k2→3: 166 bad→good vs 119 good→bad among 1,357 correlated edges; CB all k2→3: 141 vs 155 among 1,351. Not a causal or probabilistic conclusion. More training data does not monotonically improve incremental value on this fixed archive.
- Historical LOHO key checks: BC Ridge SNV CO -4.044→-40.022; CO2 -1.430→-5.890; CB Ridge SNV CO -1.655→-4.473; CO2 -0.109→-0.037; CB Ridge grid CO2 1.221→-18.366. Prior published values match to 3 decimals.
- Unique keys, full group counts and D=2A-Q per unit passed; frozen prefix checks run by worker. Independent statistical confirmation still absent.

## Reproduction

Copy the scripts from experiments/matched_composition/ to a fresh directory (no pre-existing caches/checkpoints), and obtain the original Data.zip separately. Pin Python 3.13.5, numpy 2.3.5, pandas 2.2.3, scipy 1.17.0, scikit-learn 1.8.0, pyxlsb 1.0.10 (versions from the actual experiment). Run python replay_full.py /path/to/Data.zip. An optional integer limits the next batch; rerun to resume. The replay wrapper is syntax- and existing checkpoint-schema-tested, not yet executed end to end from raw. The actual full experiment used run.py's worker and continue_sensitivity.py with prior primary results, in sequential batches. The analysis script hashes only existing archival inputs, so primary_units.csv is optional for a from-scratch replay. Never reuse unknown caches.

Remote: implementation, aggregate tables, audit and hashes. Full per-unit and per-comparison CSVs, replay inputs (primary units), historical hold and diagnostics are in the separately delivered BOF_Matched_Composition_Full.zip; not uploaded to GitHub. Raw archive is not included. Zip SHA256 117eba6c84c5068e5a3c0797866530052a4a2488a863b05c4ed47bc747fe0fb4.

## Gate

BOF descriptive composition-control P0 complete. Cross-industrial adjudication E remains: independent outcome and domain replication, nearest-literature differentiation and genuinely predictive mathematical criteria are still missing. Do not count number of fits as sample size. Next priority: independent dataset eligibility and locked replication; mechanism modeling (fixed baseline/representation, group moment covariance sensitivity) is a controlled diagnostic, not an unconditional source-only guarantee.
