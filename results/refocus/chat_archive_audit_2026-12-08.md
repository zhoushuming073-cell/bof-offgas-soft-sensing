# Archive synchronization audit — 2026-12-08

This is a retrospective audit, not another model fit. Remote active head before synchronization: bca7eefe697b60f8f4a773064efffbc58625776a. The already-completed four-round synthesis and full equal-row/all-row grid on this branch supersede the earlier chat report as scientific guidance. Do not add the overlapping comparison counts together. P0 BOF descriptive work is complete; independent industrial replication is the priority.

Local archive matched_composition_research.zip SHA256 f2cca95b640bd20fcb670d093705e89fb28f7594aed7c6aec12ab6853413bd66. All five file hashes match the earlier findings record; all extracted members byte-match the ZIP. The original Data.zip SHA256 matches the registered cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727. Original replay code uploaded in 61fc8880e957678f7082344fa6e13169bf328d45; verified local/remote Git blob 8a16d68719e3902a53cefa7e1fb2185f63c01545, 9029 bytes. No full raw replay in this audit. Run in a fresh directory with explicit Data.zip argument and dependencies numpy, pandas, scipy, scikit-learn, numba, pyxlsb.

Recomputed all 3440 paired records from 17840 distinct unit keys, using equal target-heat averages. Maximum aggregate disagreement 4.55e-13; maximum CSV-level D-2A+Q residual 1.00e-11 (rounding). 640 fixed-validation strata, 1600 source-positive comparisons and 1251 negative-target cases among them. Descriptive correlated counts only.

|direction|k|strata|pairs|positive source|reversals|target straddling strata|
|---|---:|---:|---:|---:|---:|---:|
|BC|2|80|240|33|24|2|
|BC|3|80|80|12|8|0|
|CB|2|120|1200|551|427|65|
|CB|3|120|1200|613|487|46|
|CB|4|120|600|326|251|39|
|CB|5|120|120|65|54|0|

These earlier all-row results do NOT enforce identical row counts across compositions. The separate full grid documented in results/matched_composition/README.md covers strict equal-row controls and should govern mechanism claims. The chat archive full CSVs (3.13 MB unit, 0.94 MB paired, 88.7 KB strata) remain separately supplied, not uploaded here: local container has no GitHub network access and the connected contents API accepts text, not local files. Full source and aggregate audit are now remote. No frozen branch, main, or competition repository modified.
