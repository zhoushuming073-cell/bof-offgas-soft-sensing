# Deployment-screen falsification (2026-12-08)

Active topic: cross-domain reversal of the incremental predictive value of industrial auxiliary sensor information. Parent inspected: ccc7b05c6bf5acbbb7adaa019a13afc962621871. Retrospective diagnostic, not independent replication. No other branches or old competition repository changed.

## Data and protocol

Reanalyzed all 1,440 fixed-baseline residual correction pairs from the previous experiment; pairs.csv SHA256 dc54fa3a191f3a3b8f7ad700a616af5990b13f608d47e0f5cc8ff88bb34aa458. No new BOF fit. Source-positive eligibility DS>0 (873 comparisons, 648 harmful). Source labels and target prediction energy QT alone enter proposed scores; target label-derived DT and AT enter evaluation only. The protocol was written before the new score computation, but prior outcomes were known to the project. Sensitivity was planned after primary results but before its own calculation. This is exploratory, not prospective registration. No target-based threshold tuning. All 1,440 comparisons retained; neither comparisons, folds, frames nor gases are independent trials.

## Mathematical boundary

Write h=f-b, e=Y-b, A=E[e h], Q=E[h^2], a=A/sqrt(Q) when Q>0 (zero convention if Q=0). D=2A-Q. The two label-free target screening scores use L1=2 AS-QT and L2=2 aS sqrt(QT)-QT. Accept only if DS>0 and L>0. L1 is a lower bound conditional on AT>=AS; L2 conditional on aT>=aS. These are assumptions, not verified invariances or finite-sample confidence bounds. For an unrestricted residual and QT>0 equality in the second assumption is attainable by choosing e=(aS/sqrt(QT))*h; physical outcome bounds can restrict attainability.

Without a target conditional-outcome restriction even knowing the entire input distribution and both predictions is insufficient. For bounded Y in [l,u], the pointwise risk difference is 2hY+b^2-f^2. Its sharp lower/upper population endpoints are the expectations of the pointwise minima/maxima over Y in [l,u]; choose the appropriate endpoint according to sign(h). For b,f both in [l,u], the two admissible target outcome mechanisms Y=b and Y=f produce gains -Q and +Q with identical observable target inputs. Thus whenever Q>0 its sign is not identified under the unrestricted outcome model. This elementary argument is a boundary, not a novelty claim. Unclipped correction is a separate diagnostic, not a bounded-output deployment policy.

## Primary results

|direction|kind|source positive|harmful|L1 accepted|L1 false-safe|L2 accepted|L2 false-safe|
|---|---|---:|---:|---:|---:|---:|---:|
|BC|clipped|40|35|2|2|6|4|
|BC|linear|38|35|1|1|4|2|
|CB|clipped|406|286|216|128|281|177|
|CB|linear|389|292|174|105|216|134|
|total|dependent descriptive counts|873|648|393|236|507|317|

AT>=AS violated in 667/873; aT>=aS violated in 733/873. The bounds are false on those observed cases. Both screens reject many harmful cases yet also retain harmful cases; do not call this reliable safety. Always-reject yields zero incremental gain. Raw-scale aggregated gain/AUC mix gases and should not support pooled performance inference. The secondary analysis stratifies direction, correction type and gas, computes relative policy gain against baseline risk and matched acceptance counts. At L1's coverage, candidate/source-gain rank/energy-ratio rank yield 236/274/231 harmful among 393 accepted. At L2's coverage the counts are 317/357/320 among 507 accepted. No clear gain over the simple target/source energy ratio. The energy comparator's threshold here is a matched-coverage ranking diagnostic, not a calibrated prospective cutoff. Negative and positive results are preserved; no selection of a favorable preprocessing/gas.

## Finite swap check

500 independent synthetic moment configurations (seed 20261208; dimensions 2-16, ridge lambda sampled log-uniformly in [0.001,10]) tested the previous exact single-swap coefficient and target gain change formula against direct fits and direct prediction loss. Max absolute coefficient error 5.551115e-16, gain error 8.881784e-16. Synthetic validation only, no new BOF finite-swap test.

## External candidate and literature gate

NASA official Milling Wear catalogue https://data.nasa.gov/dataset/milling-wear and PCoE repository https://www.nasa.gov/intelligent-systems-division/discovery-and-systems-health/pcoe/pcoe-data-set-repository/ support the candidate's machining-condition boundaries and separate VB wear reference; catalogue lists public access and a government-works license reference, but donated UC Berkeley data require attribution and license scope verification before redistribution. Published description (https://pmc.ncbi.nlm.nih.gov/articles/PMC5456480/) documents intermittent VB measurements. The official archive https://phm-datasets.s3.amazonaws.com/NASA/3.+Milling.zip could not be obtained in the runtime (DNS failure with curl, separate download failed). No raw-file inspection, case independence verification or target gains. Treat as controlled laboratory machining candidate, not production replication. No claim of external success.

Ben-David et al. (2010) https://proceedings.mlr.press/v9/david10a.html already establish no-label domain-adaptation limitations. Robust estimation of loss-based measures under covariate shift https://doi.org/10.1002/cjs.11815 addresses source-to-target risk estimation under assumptions; these nearby methods prevent claiming originality from the general non-identification or transport-bound idea. Full theorem-level novelty audit remains incomplete.

## Reproducibility

Full delivered bundle Deployment_Screen_Falsification.zip SHA256 5600645674f45da5ec7ea5d50096393963c3479a610c2638099725d64f599378 contains exact previous pairs.csv, executable scripts, protocols, all row-level outputs and manifest. It does not contain raw sensor data. To run repository scripts, put the hash-matching previous pairs.csv in experiments/deployment_screen/ (not committed here), then run python experiments/deployment_screen/prospective/audit.py and python experiments/deployment_screen/prospective/sensitivity.py. Dependencies numpy, pandas, scikit-learn. Script hashes:
- audit.py cd4f0181811ea3ce8f88f9aad9e73f5873882d04f2e92811f729594e6e814c22
- sensitivity.py 6264ff164814a5f46ac71a7a9d96f4c26168e4abb2a791a6c59e245838779523
- protocol.md ea5d8e1991f7ab90b347e673735052832a4a8c7af6e457fa105df1fd8c6e1d72
- sensitivity_protocol.md 03853b39b6c89d9250ea26a882ae24ad996833beac4f3bb1003dde88294eed0d

Decision: reject these two candidates as research contributions, not the full phenomenon. Preserve E (no cross-industrial generality) and Q2 not ready. Prioritize qualifying independent data and verifying whether observable operating conditions permit a defensible residual-alignment restriction; without it, do not manufacture unlabeled guarantees or tune BOF thresholds. Stop or narrow according to RESEARCH_SCOPE.md.
