# Executed matched-composition study — 2026-12-08

Protocol frozen at ec81228ecc73e04ca1981cc29c1320ef09b55016 before fitting. Raw archive SHA256 matched prior experiment. All 10 heats and 12,449 scored frames read; 66 training subsets, 17,840 unit rows, 3,440 paired source/target gas scores and 640 fixed-validation composition strata. All loss identities and disjointness checks passed. No missing D/A/Q in paired results. Alternative numeric BIFF12 reader validated first three complete rows per heat against pyxlsb; Python 3.13.5, numpy 2.3.5, pandas 2.2.3. Historical Ridge-SNV LOHO mean D_S/D_T reproduced (BC CO2 −1.429954/−5.889519, CO −4.043943/−40.022028; CB CO2 −0.108649/−0.037083, CO −1.654960/−4.472944). Historical CB Ridge grid CO2 1.221000/−18.366367; fixed sorted-half SNV all four rounded historical anchors also agree. These are numeric regression checks, not exhaustive reader equivalence.

## Primary results (descriptive, not independent trials)

CB (6C→6B), k=3, CO2, Ridge; 60 validation/subset combinations per preprocessing method. Number of source-positive combinations / reversals among them / number of fixed validation heats with positive-source candidates of BOTH target signs:

| prep | positive | reversal | both target signs |
|---|---:|---:|---:|
| raw | 46 | 39 | 3 |
| grid | 46 | 39 | 3 |
| SNV | 42 | 31 | 4 |
| MSC | 40 | 19 | 4 |
| SG | 49 | 35 | 5 |

CB grid CO: 27/60 source-positive, all 27 reverse; no fixed-validation positive-source stratum with both target signs. BC k=2 grid CO: 3/12 positive, 1 reverses, one stratum with both signs; BC grid CO2: 1/12 positive and reverses. CB PLS grid CO2: 35/60 positive and all reverse; PLS-SNV CO2: 32/60 positive, 11 reverse, four fixed-validation strata with both signs. Therefore model/processing dependence and direction asymmetry remain. Full archive includes all negative results and size sensitivities, not only these examples.

One illustrative post hoc contrast: CB, k=3, same source validation heat 6C02107, identical four-heat target panel, Ridge grid CO2:
- training 6C02057, 6C02058, 6C02108: D_S=3.778832, D_T=−19.518028, A_T=−5.469358, Q_T=8.579311, half_T=−7.614186;
- training 6C02058, 6C02059, 6C02060: D_S=0.700480, D_T=1.766564, A_T=1.831632, Q_T=1.896699, half_T=1.357457.
All ten training subsets in this stratum have positive D_S, seven have negative D_T. The largest observed source gain corresponds to the worst observed target gain in this stratum. This is an archive counterexample to ranking transfer; no population incidence, causal hardware or universal claim. Both predictors are refit so the composition effect does not isolate the augmented correction from baseline change. Negative A implies no strictly positive scalar rescaling of that fixed correction can help in the evaluated target panel; this is existing squared-loss algebra, not a novel theorem.

## Evidence boundaries / decision

Matched-size composition sensitivity now holds on reused BOF archive. Not a confirmation of cross-industrial commonality, not a prospective experiment, no population p-values from shared folds or frame counts. Independent industrial dataset, fixed-baseline residual diagnostic, full literature differentiation and prospective criterion remain blocking; Q2 not ready. Keep existing scientific gate E for universal claims. Relevant adjacent work: Giacomini & Rossi (2009) DOI 10.1111/j.1467-937X.2009.00545.x; (2010) DOI 10.1002/jae.1177; 2026 industrial soft-sensor transfer review DOI 10.1021/acs.iecr.5c05144. Do not claim novelty from general forecast breakdown. Independent controlled laboratory candidate UCI Gas Sensor Array Drift at Different Concentrations (dataset 270, 13,910 exposures, 16 sensors, 10 batches); eligibility not established for production deployment, no outcome gains inspected, no data experiment performed.

Full executed code and CSV artifacts were generated in the chat runtime and supplied separately as an archive; this commit records findings and file hashes, not the actual full files. SHA256:
- matched_composition.py d6b1c4bd6cfce1de2b13a6de7f96fc1dea9c6fc9d972a4c2ae254c8904bfb961
- unit_scores.csv 152f530bf9b7c0ebc9be0e1549b0c9b8feaa926e6036efbb8c6e86c3ebe46323
- pairs.csv ea418486da87185c0665f3402b1d1298e580702a2df596faa1add3f557185107
- composition_summary.csv 76bfd09f9cd72d5967e41349af1210395cc9cc3873f9278910d3ea56e007b0db
- manifest.json 7f0c9c69f5f27ee0f7b00335df5eff77551e68461c9f3b0d9ba8d6e346140717
