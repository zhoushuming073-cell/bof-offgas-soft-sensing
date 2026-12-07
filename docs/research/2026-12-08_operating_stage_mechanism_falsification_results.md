# Operating-stage composition H1: locked intervention result (2026-12-08)

Active topic only. Locked protocol: 63f462fa1dc4d6586174cb33e17dbf97eb46d465, protocol blob e33ce8ad28f43573b2237c32d9a0a321ea2d1ec6. No threshold change. This is a descriptive retrospective BOF archive falsification, not the independent prospective experiment.

## Decision: FAIL
Rebuilt all 10 heats, 12,449 scoring frames. Fixed source-only baseline, representation, ridge lambda=.3, training indices, validation and target panels. Causal net oxygen at publication time (30s horizon), stages [0,1000), [1000,2000), [2000,infinity). Original equal heat/frame weights vs exact 1/3 within-heat stage weights. Both directions, five optical transforms, two gases, all single-heat swaps, linear primary and clipped sensitivity. All heats cover all stages; no exclusion. No target labels enter fitting; target outcomes used only for the locked evaluation eligibility and scoring. All 3,840 contrasts retained, including nonmaterial contrasts.

|kind|all contrasts|material eligible|success|required|rate|persistent material switch|gap increased|median C1/C0|operational rescue|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|linear primary|1920|52|4|35|7.6923%|41|30|1.0293058|4|
|clipped sensitivity|1920|85|4|57|4.7059%|73|62|1.1210004|4|

Success iff C1<=0.5 C0 AND no remaining opposite target signs with both magnitudes >=.05. All 52 and 85 material comparisons retained both positive source gains after matching. The four passes represent two underlying swap/validation cases, repeated in raw and grid treatments. No new independent replicates; do not treat these dependent counts as binomial samples. Withdraw dominant operating-stage composition explanation for this archive. Does not identify an alternative physical mechanism or prove population-wide falsity.

Primary persistent counterexample CB, CO, raw, held-out 6C02060. Training A 6C02108/6C02058/6C02059, B 6C02108/6C02058/6C02107. Original GS A/B=.066486/.011900, GT=-.237876/+.065809; after stage matching GS=.064405/.018927, GT=-.325724/+.062277. C0=.303685, C1=.388000, ratio 1.277643. Exact balancing worsens contrast by 27.76%. Posthoc illustrative example, not a selected primary test.

Sham control: seed 20261208, 100 within-heat weight permutations per eligible comparison (same weights, same ESS). Linear 0/5200 passes, clipped 0/8500. Median sham ratio .9974185 and .9990595. Stage matching occasionally attenuates more than sham but fails the predeclared dominance gate. No p-value. All stage weights balance to within 2.22e-16; max weighted direct ridge coefficient error 4.61e-14 (720 checks). Matched ESS range BC 1185.24–1190.00 vs 1192 original; CB 1747.75–1815.25 vs 1836 original. No major support/ESS collapse.

## Execution audit and reproduction
The original fit loop completed all 15,360 per-unit scores, 2,880 model-arm scores, 3,840 contrasts, 13,700 sham scores. Final comparison against prior archive threw a merge assertion because equivalent training heat sets had different string ordering. Corrected only the join keys by canonicalizing heat identifiers and ran independent post-fit accounting against unchanged outputs; all 1,440 original pairs and all contrast/weight/sham accounting passed. No refit or criterion changes. Corrected full-run script syntax-checked but not rerun from raw. Initial failure log, exact executed code and corrected code retained separately. Reader check against pyxlsb first 3 rows per heat, not all-cell equivalence.

Max archived reproduction discrepancies DS 1.7963e-11, DT 4.6663e-7 (within relative/absolute tolerance 1e-9/1e-7), rbS 9.024e-13, rbT 7.959e-13. Raw SHA256 cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727. Python 3.13.5, numpy 2.3.5, pandas 2.2.3, scipy 1.17.0, scikit-learn 1.8.0.

Full archive BOF_Stage_Intervention_Falsification.zip (delivered separately in chat, raw data excluded) SHA256 4a2fef342080996cd0ccddb5444249d5d4422edd330e503a71ff92fbaf812115.
- original executed run.py (archive run_original.py) d05c40b850f003e7a42bbf8ddf0e49ea642f10255a8777ce52641e3d82899467
- join-only corrected run.py e763d2236483a03d3304209c8c75743c2210ea4cb487e6695ddad552c0dbe99f
- rebuild.py d30a575b643c13a25dde160a7018f6be349051ba43379f2298d92f990fb44ac1
- audit.py a6fb3f42e2a30dade729744ba312c9e3f718230c46602ca4266f26045cd41e57
- summary.csv c7bcddab255e3c006bcc28cee5737ad362358faeb63621cebb4f34ffff1c15cf
- contrasts.csv b80294aa1e41c8f3d040cc6be8baa93850f9ebbd68512bd61439c659ce6e5f3e
- sham.csv d1fb03a1c2f34a524ef0d3ae5bda631d1a1f29bb59e96f9dd1a03220a8b3be0f
- pairs.csv d40baaf3131d447e47250b7588066e98c86a2dded0b518d2920ecdcef8b38d3b
- units.csv fb1b5a29a735b3dfe51cac42b44c8bcdf220810091b1846fc8a95853021a0b06
- reference_pairs.csv dc54fa3a191f3a3b8f7ad700a616af5990b13f608d47e0f5cc8ff88bb34aa458

Decision: retain negative outcome, no posthoc stage redefinition. The unique active topic remains unchanged; SCI Q2 originality not established. No alternative hypothesis or new theorem branch introduced in this run. No other branches or prior competition repository modified.
