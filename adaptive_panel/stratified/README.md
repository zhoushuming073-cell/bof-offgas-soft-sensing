# Round 2: an explicit sampling design for a shared calibration

This supplement extends the fixed-panel methods draft without changing the pinned first-round study. It adds exact **fixed-quota** certificates, a separate **same-device transfer** dataset, and a **post-lock cost comparison**. No original BOF workbook is included, and none of the new series is from a furnace. The proofs concern a frozen population, not predictions on unseen future weeks.

- [Theory and nearest prior work](QUOTA_THEORY.md): exact convolution and a one-word integer DP; fixed-rank and first-relaxation shortcuts; why a deterministic prefix can have worst-case risk 1.
- [Design lock](QUOTA_LOCK.md): fixed before the quota outcomes, does not make reused archives blind.
- [Rouen source lock](ROUEN_LOCK.md): signed before opening the two CSVs or fitting, selects two same-device changes in opposite directions. Internal timestamped record, not a prospective acquisition study.
- [Cost check](LOTTERY_NOTE.md): optional ex-ante lottery, not the original 20% analysis. A simple fixed-rank competitor is decisively cheaper.

## Offline verification

From the candidate root with the supplied first-round evidence and study.py, use Python 3.12 and NumPy 2.3.5. This folder can live alongside the old code; pass the exact base directory if stored elsewhere. No credentials, original BOF workbooks or raw third-party records are needed.

    python -B stratified/verify_round2.py --base .

The verifier checks the study's input hashes, every file in the supplement, independent integer-geometry tests and exact lottery models, plus all derived comparison tables from timestamped moments in a temporary folder. Do not run with -O. With supplied raw Rouen CSVs (both version 2), pass --rouen-raw DIR to also check the source estimators and row ledger; download links and source checks are in [rouen.py](rouen.py). To acquire those two files directly and regenerate moments:

    python -B stratified/rouen.py --out local-rouen
    python -B stratified/replay_quota.py --base . --rouen local-rouen/rouen_moments.csv --out local-quota

Direct raw retrieval needs network access; these URLs lead to public source downloads. The packaged moments and verified comparison tables are reproducible offline.

## Main findings

1. With 24 weeks, two groups of 12, and two independently drawn calibration weeks per group, every draw represents both halves. Pooled uniform sampling omits a whole half on 990/10,626 draws. Nevertheless at positive tolerance and at least eight breaches, the rank-one **worst-case** bound rises from 17.13% to 18.00%, and the first positive monotone relaxation's bound rises from 32.20% to 49.49%. The exact denominators are 10,626 and 4,356. This is a consequence of changing the law, not a comparison between two independent measured experiments. All five sizes retain only rank one in the fixed positive nondecreasing class under the original .20 budget.
2. In raw London 5→3, quota sampling increases activation by mandating two draws in the half that contains the only favorable (last) week: 360/1,620 versus 816/3,876. Nevertheless the h=6 empirical tail decreases from 220/3,876 to 90/1,620; mean gain remains negative. Thus a quota can change the number of cases selected without forcing a monotone change in observed harms. Neither experiment fixes the time ordering.
3. **Rouen, northern France.** Two nodes were physically moved between traceable co-locations after training on the first site. ASE4: 511 training and 2,077 target pairs; ASE12: 645 and 2,148. Both retain all 13 target weeks, but share an archive and station network. ASE4 has just one at-risk week at c=.01, so the primary h=4 event is impossible. ASE12 actually reaches that event on 115/715 pooled and 54/315 quota draws (16.08% and 17.14%), below exact bounds 126/715 and 60/315. Both improve in mean squared accuracy while retaining individual failures. Their adverse counts (0 and 2) prevent either from ever invoking 1112's extra rank. This validates neither adaptivity nor BOF performance. The earlier-only empirical comparison is kept separately, with no probability attached.
4. **Post-lock direct cost benchmark.** In Air, a quota lottery over seven lower-retained-record weeks and 17 higher weeks can reduce expected labeled hourly pairs while controlling a tail. At worst-case budget 1/3 the optional relaxation costs 579.66 pairs, versus only 520.47 for a first-rank lottery. Under the original 20% budget the best fixed-rank lottery uses 561.65 pairs; no quota mixture rescues 1112 under unrestricted alignments. These are expected counts, not validated time or money saved.

## File map

- [quota.py](quota.py): keyed per-group population counts, independently uniform quotas, nonconstant rank map depending on total sampled adverse signs. Implemented endpoints are unconditional tail and mean. The optional true per-group sign counts are oracle-only. The exact word has group and sign labels (e.g. 2D) and is a mathematical witness, not an inferred ordering of measured weeks.
- [verify_quota.py](verify_quota.py), [quota_test.json](quota_test.json): direct integer quadratic-loss geometry, 3,196 unconditional count/mean checks, 9,088 known composition checks, 142 fixed-rank checks, weighted lottery cases and cap ties.
- [replay_quota.py](replay_quota.py): 648 performance cells, 120 composition cells, 24 cost cells and 1,416 ordered exact empirical≤oracle≤universal comparisons. Uses the pinned first-round empirical decision implementation. Same weekly labels recur across all draws and many variants, so counts are not independent experimental trials.
- [rouen.py](rouen.py), [moments](outputs/rouen_moments.csv), [eligibility and attribution](outputs/rouen_audit.json): two newly fitted ridge pairs, versioned original files not republished. Data credited to Michel Bobbia and Emma Thulliez, [Mendeley Data V2](https://doi.org/10.17632/82dnstrd93.2), CC BY 4.0, ATMO Normandie. Cite the [companion data paper](https://doi.org/10.1016/j.dib.2023.109398), Table 1.
- [Designs](outputs/quota_design.csv), [performances](outputs/quota_performance.csv), [sign activation](outputs/quota_activation.csv), [retained reference counts](outputs/quota_costs.csv), [profiles with attaining words](outputs/quota_bounds.csv), [panel diagnostics](outputs/quota_panel_summary.csv).
- [verify_lottery.py](verify_lottery.py), [lottery_check.json](lottery_check.json), [verify_fixed_lottery.py](verify_fixed_lottery.py), [fixed_lottery_check.json](fixed_lottery_check.json): rational optimum constraints checked by distinct calculations for the exploratory lottery and its necessary comparator.

## Limits

Units and the eligible frame must be fixed before the reveal law. The strict event is a relative increase in baseline **mean squared error**, not a physical safety event. A rank chosen by inspecting test labels changes the rule. Quota labels must really be randomized within groups; convenience sampling, missing-as-unavailable without a declared frame and stopping after seeing some errors all change the likelihood. The transfer analyses apply to retrospective fixed source and target episodes, not a monitoring deployment. No outside raw archive with aligned independent BOF flame spectra, CO/CO₂, oxygen and heat/time data was added.
