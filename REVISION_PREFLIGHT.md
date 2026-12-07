# Revision preflight • 7 December 2026

Gate closed to implementation until the checks below were recorded. GitHub compare reported identical histories for paper-production and paper/v1-sci-q2-revision at 60a9078ff84c78b39258bcf1c059fdc4b65235c1. A private Git checkout was unavailable. Inventory reconstructed from the initial commit and six first-parent compare ranges through the tip, downloading the scripts, tests and relevant evidence at the pinned SHA. The working copy is selective. Remote updates must inherit the entire original tree.

## 1. Raw inputs and blockers

SHA-256 checked on local attachments, in input order.

* Data.zip cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727. Ten readable XLSB sheets with sequence, 2047 channels, cumulative oxygen, CO2 and CO. No raw/cache NPZ supplied. Rebuild from workbooks. Clock-1 uses 1 s for 6C02057 and 0.5 s elsewhere. No validated plant rate specification or independent BOF campaign.
* Indoor fire CSV b431b611a44e4282510bd53158aaa71512554481433d8f3a90f9475c17134839. Archived injected-lag summaries present. No individual trial predictions needed.
* Zenodo zip 925aa32cdb9ba8af7bef180b1ee0997f9f29e97b9c23a504c19463918c5828ca. Both raw MATLAB sets readable (3030 cells each), 1024 wavelengths. Condition prediction files absent. Refit from SET1. Both external hashes match experiments/external_validation_round1/results/run_manifest.json, superseding erroneous transcriptions in the previous editorial ledger.
* Recovered claim3_verification.zip 64d1d21932f1d519f3025654147d592440d911ce8686d239995238f7b45e85ab outside Git, all five source digests match results/claim3_robustness/source_SHA256SUMS.txt. No missing binary blocks requested runs. Data redistribution and permission for publication remain unconfirmed.

## 2. Window provenance

experiments/claim1_real_data/validate.py, windows defaults and main scan use 180 s. Regression loop explicitly passes (60,120,90), i.e. 60 s detrending, 120 s window, 90 s maximum lag, 60 s stride on 2 s grid. Figure 1b uses the latter (89 Clock-1 windows). The 90 s lead-selection routine is separate.

## 3. Pooled raw outcomes

Unmodified workbook columns, all 13,589 rows, linear-interpolation quantiles. Values are in analyzer units.

|Gas|min|1%|99%|max|max absolute adjacent change within heat|
|---|---:|---:|---:|---:|---:|
|CO2|0|0|23.97|24.55|12.69|
|CO|0|0|58.91|63.79|32.57|

[0,100] is conservative on these observations. Archive-wide extrema and rates are retrospective sensitivity inputs, never prospective guarantees.

## 4. CO

results/falsification/exp1_summary.csv, exp4a_physics_summary.csv and exp4b_loso_summary.csv include both gases, mixed LOHO, both full directions and reduced groups. Fixed 30 s open-loop symmetric CO R2 is -0.573674 (B to C), 0.683845 (C to B). Do not mix all six and regular five. Matched summary_CO2_open_selected.csv alone cannot fill this table.

## 5. Code-to-model map

* experiments/falsification/common_h1.py, exp1_symmetric_ablation.py and exp4_physics_loso.py. Dose grid 0:25:5000. Rank-two centered template SVD scores regressed on nine startup entries by ridge 10 (six nonconstant optical features), clipped test z at 3. Features 16 process, 64 or 160 spectral, 16 interactions. Equal heat average of within-heat mean squared residual plus alpha times squared coefficients (intercept factor 1e-8), one-second training grid, standardized and clipped at 5. Original alpha (.03,.3,3), residual multipliers (.25,.5,1), median plus similarity for CO2 or fPCR for CO. Symmetric adds alpha 30, multiplier .1 and both bases. Physics replaces broadband with seven log integrals, shoulder contrasts, log color and clipping fraction. Feedback grid 0:.1:1.5. Source inner LOHO. experiments/claim2_matched/{prepare,run}.py uses the compact six-coordinate descriptor.
* Recovered dro.py and conic_check.py. A squares RMS residual plus radius times optical norm. B averages MSE plus twice radius times optical norm times absolute heat-average residual plus squared radius times squared norm. Same ridge penalty, alpha (.03,.3,3), radius (0,.1,.3,1), auxiliary gate (1,2,4). filter.py uses local weighted slope (10 s half-life), 5 s reversible whitened OU transition eigenvalues clipped to [.02,.995], measurement covariance .05 times stationary covariance. No joint fit.
* experiments/claim3_redesign/validate.py adapt. Discounted cross-products of disagreement and baseline residual divided by discounted disagreement energy plus source MSE, half-life 60 s. Hedge starts at odds 1:9 and adds D/(2 scale) to log odds. Ledger reserves worst endpoint debit, replaces it upon settlement, fractional budgets 0,.05,.20.

## 6. Original numbering and metadata

Original cited subset sorted by abbrvnat, not file order. [7] ChoiKimKim2026SurvivalBounds, [14] Guo2025Reblowing, [20] KoningVanMeer2026AnytimeValid, [23] TransferSoftSensorsIECR2026, [38] Zhang2026PPRM. Only [14] and [23] have literal “and others”. Publisher pages identify Guo, He, Li, Feng (10.3390/ma18194631) and Liu, Zhu, Yang, Chen, Wong, Yao (10.1021/acs.iecr.5c05144). Recheck author order, DOI/version, final year, volume, issue and pages for every entry below, including uncited records.

* Wu2026FlueGas author  = {Wu, Xuezhi and Zhao, Hui and Xiao, Yuxuan and Zhang, Jialong and Wang, Kai and Han, Yang and Yang, Aimin} | year    = {2026} | doi     = {10.1177/03019233251382772}
* An2026Decarburization author  = {An, Jiazhe and Tan, Yuxin and Zhao, Yuxuan and Wu, Xuezhi and Han, Yang and Yang, Aimin} | year    = {2026} | volume  = {16} | number  = {6} | pages   = {3059} | doi     = {10.3390/app16063059}
* Guo2025Reblowing author  = {Guo, Yuanzheng and others} | year    = {2025} | volume  = {18} | number  = {19} | pages   = {4631} | doi     = {10.3390/ma18194631}
* Chai2025CrossDomainSurvey author  = {Chai, Zheng and Zhao, Chun-Hui and Huang, Biao} | year    = {2025} | volume  = {149} | pages   = {103408} | doi     = {10.1016/j.jprocont.2025.103408}
* TransferSoftSensorsIECR2026 author  = {Liu, Y. and others} | year    = {2026} | volume  = {65} | number  = {16} | pages   = {8103--8125} | doi     = {10.1021/acs.iecr.5c05144}
* Zhang2026PPRM author    = {Zhang, Guangyi and Cai, Yunlong and Yu, Guanding and Simeone, Osvaldo} | volume    = {306} | year      = {2026} | url       = {https://arxiv.org/abs/2602.02229}
* ChoiKimKim2026SurvivalBounds author       = {Choi, Won Gi and Kim, Sun-Ho and Kim, Min Soo} | year         = {2026} | doi          = {10.48550/arXiv.2610.09658} | url          = {https://arxiv.org/abs/2610.09658}
* KoningVanMeer2026AnytimeValid author  = {Koning, Nick W. and van Meer, Sam} | year    = {2026} | volume  = {88} | number  = {4} | pages   = {1366--1384} | doi     = {10.1093/jrsssb/qkag050}
* Cox2025WeakIdBounds author  = {Cox, Gregory F.} | year    = {2025} | volume  = {252} | number  = {A} | pages   = {106111} | doi     = {10.1016/j.jeconom.2025.106111}
* Ham2026SCALE author       = {Ham, Dae Woong and Zhao, Xuejun and Jasin, Stefanus and Yang, Fenghua} | year         = {2026} | doi          = {10.48550/arXiv.2609.28859} | url          = {https://arxiv.org/abs/2609.28859}
* Skiredj2026PartiallyIdentifiedTickets author       = {Skiredj, Abderrahmane and Skiredj, Ali and El Fallah Seghrouchni, Amal} | year         = {2026} | url          = {https://arxiv.org/abs/2611.07567}
* DegenneSerre2026OptimalRates author       = {Degenne, R{\'e}my and Serr{\'e}, Guillaume} | year         = {2026} | url          = {https://arxiv.org/abs/2612.05673}
* Mueller2025FlameChemiluminescencePaper author  = {M{\"u}ller, Andre and Ersoy, Veysel and Menser, Jan and Endres, Torsten and Schulz, Christof} | year    = {2025} | volume  = {23} | pages   = {100345} | doi     = {10.1016/j.jaecs.2025.100345}
* Mueller2025FlameChemiluminescenceData author       = {M{\"u}ller, Andre and Ersoy, Veysel and Menser, Jan and Endres, Torsten and Schulz, Christof} | year         = {2025} | doi          = {10.5281/zenodo.14733117} | url          = {https://doi.org/10.5281/zenodo.14733117}
