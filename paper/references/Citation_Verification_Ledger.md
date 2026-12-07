# Citation Verification Ledger — Manuscript V0.1

**Audit Date:** 2026-12-07  
**File Audited:** [`references.bib`](references.bib) (38 entries)

Every reference cited in Manuscript V0.1 was checked against publisher metadata, Crossref/DOI records, Zenodo/Mendeley dataset landing pages, or arXiv abstract records. Preprints are explicitly labeled as `arXiv preprint` and are **not** counted as peer-reviewed journal publications. Where full text was behind a publisher paywall or only bibliographic/abstract-level inspection was possible in this environment, the verification tier is recorded transparently below.

| BibTeX Key | Year | Type | DOI / Persistent Identifier | Verification Tier | Role in Manuscript |
| --- | :---: | --- | --- | --- | --- |
| `Han2020IIoT` | 2020 | Journal (`IEEE TII`) | `10.1109/TII.2019.2948100` | Publisher metadata + abstract | Converter-mouth flame spectrum soft sensing background & shared hardware lineage check |
| `Wu2026FlueGas` | 2026 | Journal (`Ironmaking & Steelmaking`) | `10.1177/03019233251382772` | Publisher DOI + competition verified bib | Recent BOF flame-spectrum flue-gas modeling & potential data-provenance overlap check |
| `An2026Decarburization` | 2026 | Journal (`Applied Sciences`, OA) | `10.3390/app16063059` | Full OA text sections verified via MDPI | Averaged-spectrum CCF delay alignment paradigm & two-converter (7+6 heats, 0.5 s, ~2048 ch.) provenance-overlap audit |
| `Xie2024OffGasForecasting` | 2024 | Journal (`Int. J. Comput. Intell. Syst.`, OA) | `10.1007/s44196-024-00713-3` | DOAJ / Springer metadata + abstract | Fixed-horizon (32 s ahead) BOF off-gas profile forecasting vs physical transport delay distinction |
| `Guo2025Reblowing` | 2025 | Journal (`Materials`, OA) | `10.3390/ma18194631` | Publisher DOI (`author` truncated with `others` per verified seed; flagged for final camera-ready author expansion) | Reblowing-stage converter carbon prediction using physics-informed sequence models |
| `KattenbeltRoffel2008` | 2008 | Journal (`Metall. Mater. Trans. B`) | `10.1007/s11663-008-9184-0` | Verified DOI + competition mechanism archive | Measured step-response dynamics during BOF main blow |
| `Sandloebes2011InSitu` | 2011 | Journal (`Steel Res. Int.`) | `10.1002/srin.201000223` | Verified DOI + author order corrected (`Sandlöbes, Senk, Sancho, Diaz`) | Direct in-situ off-gas CO/CO2 measurement breaking upstream latent-reaction symmetry |
| `LiWeiYu2011OffGas` | 2011 | Journal (`Fuel`) | `10.1016/j.fuel.2011.01.022` | Verified DOI | CFD modeling of top-blown converter off-gas formation and hood mixing |
| `DeringSwartzDogan2020` | 2020 | Journal (`Processes`, OA) | `10.3390/pr8040483` | Verified DOI | Multiphase dynamic modeling of BOF decarburization and residence dynamics |
| `MitasSchenk2024` | 2024 | Journal (`Metall. Mater. Trans. B`) | `10.1007/s11663-024-03058-6` | Verified DOI | Hot-spot oxygen partitioning in BOF steelmaking |
| `Cai2024WaterModeling` | 2024 | Journal (`J. Iron Steel Res. Int.`) | `10.1007/s42243-023-01072-7` | Verified DOI | Converter bath fluid-flow and mixing residence phenomena |
| `Wang1992CalibrationTransfer` | 1992 | Journal (`Appl. Spectrosc.`) | `10.1366/0003702924124808` | Verified DOI | Classical spectrometer calibration transfer foundation |
| `Mears2016FunctionalPCR` | 2016 | Journal (`AIChE J.`) | `10.1002/aic.15172` | Verified DOI | Functional principal component regression for industrial batch trajectories |
| `Sansana2020IrregularDelays` | 2020 | Journal (`Ind. Eng. Chem. Res.`) | `10.1021/acs.iecr.9b05105` | Verified DOI | Industrial sensor fusion under irregular sampling and varying measurement delays |
| `Chai2025CrossDomainSurvey` | 2025 | Journal (`J. Process Control`) | `10.1016/j.jprocont.2025.103408` | Publisher DOI + author metadata (`Chai, Zhao, Huang`) | Survey of cross-domain transfer and negative transfer in industrial process monitoring |
| `TransferSoftSensorsIECR2026` | 2026 | Journal (`Ind. Eng. Chem. Res.`) | `10.1021/acs.iecr.5c05144` | ACS publisher page (`65(16):8103–8125`; full author list behind ACS header, flagged for BibTeX export check before journal submission) | Systematic review of transfer learning and negative-transfer mitigation for process soft sensors |
| `KnappCarter1976GCC` | 1976 | Journal (`IEEE TASSP`) | `10.1109/TASSP.1976.1162830` | Verified DOI | Classical generalized cross-correlation and prewhitening theory for time-delay estimation |
| `ZhangXu2015DelayIdentifiability` | 2015 | Journal (`J. Sound Vib.`) | `10.1016/j.jsv.2015.09.034` | Verified DOI | Prior art on time-delay identifiability under incomplete measurements |
| `ChoudharyMitra2014BlindDeconv` | 2014 | **Preprint** (`arXiv:1411.3810`) | `arXiv:1411.3810` | arXiv record | Fundamental non-identifiability / ambiguity kernel limits in blind deconvolution |
| `Roberts2017BlockedCV` | 2017 | Journal (`Ecography`, OA) | `10.1111/ecog.02881` | Verified DOI | Grouped/cluster-level cross-validation under serial and hierarchical dependence |
| `ElGhaouiLebret1997RobustLS` | 1997 | Journal (`SIAM J. Matrix Anal. Appl.`) | `10.1137/S0895479896298130` | Verified DOI | Foundational norm-bounded / SOCP robust least-squares prior art |
| `Manski2005MissingData` | 2005 | Journal (`Int. J. Approx. Reason.`) | `10.1016/j.ijar.2004.10.006` | Verified DOI | Foundational sharp partial identification under missing outcomes |
| `Molinari2008Misclassification` | 2008 | Journal (`J. Econometrics`) | `10.1016/j.jeconom.2007.12.003` | Verified DOI | Foundational partial identification under misclassified discrete measurements |
| `BenDavid2010Impossibility` | 2010 | Conference (`AISTATS` / `PMLR v9`) | `proceedings.mlr.press/v9/david10a.html` | Full OA proceedings | Impossibility of domain adaptation from source labels + unlabeled target marginals alone |
| `Donoho1994OptimalRecovery` | 1994 | Journal (`Ann. Stat.`) | `10.1214/aos/1176325367` | Verified DOI | Modulus-of-continuity minimax theory constraining standalone novelty of box-threshold formulas |
| `Kossen2021ActiveTesting` | 2021 | Conference (`ICML` / `PMLR v139`) | `proceedings.mlr.press/v139/kossen21a.html` | Full OA proceedings | Active testing and importance-weighted label acquisition for sample-efficient risk evaluation |
| `PodkopaevRamdas2022RiskMonitoring` | 2022 | Conference (`ICLR`) | `arXiv:2110.06177` | Verified proceedings / arXiv | Sequential risk monitoring of deployed models under distribution shift |
| `Angelopoulos2023PPI` | 2023 | Journal (`Science`) | `10.1126/science.adi6000` | Verified DOI | Prediction-powered inference combining unlabeled predictions with small gold-standard label sets |
| `ZrnicCandes2024ActiveStatisticalInference` | 2024 | Conference (`ICML` / `PMLR v235`) | `proceedings.mlr.press/v235/zrnic24a.html` | Verified PMLR record | Active label allocation for prediction-powered statistical inference |
| `Fisch2024StratifiedPPI` | 2024 | Conference (`NeurIPS`) | `arXiv:2406.04291` | Verified arXiv / NeurIPS | Stratified prediction-powered inference and Neyman-style stratum allocation |
| `ChoeRamdas2024ComparingForecasters` | 2024 | Journal (`Oper. Res.`) | `10.1287/opre.2021.0792` | Verified DOI | Anytime-valid sequential comparison of paired forecasters via confidence sequences |
| `Zhang2026PPRM` | 2026 | Conference (`ICML` / `PMLR v306`) | `arXiv:2602.02229` | Full arXiv abstract + ICML acceptance record verified | Prediction-powered anytime-valid risk monitoring for detecting harmful shifts |
| `ChoiKimKim2026SurvivalBounds` | 2026 | **Preprint** (`arXiv:2610.09658`) | `10.48550/arXiv.2610.09658` | arXiv landing page verified (`Choi, Kim, Kim`, Oct 2026) | Closest recent preprint on direct sharp partial identification of paired risk differences for locked predictors without target outcomes |
| `Howard2021ConfidenceSequences` | 2021 | Journal (`Ann. Stat.`) | `10.1214/20-AOS1991` | Verified DOI | Nonasymptotic time-uniform supermartingale confidence sequences |
| `KaufmannCappeGarivier2016BAI` | 2016 | Journal (`JMLR`) | `jmlr.org/papers/v17/14-301.html` | Full OA journal record | Change-of-measure stopped-KL sequential lower-bound foundation |
| `NitinawaratVeeravalli2015NonUniformCost` | 2015 | Journal (`Sequential Analysis`) | `10.1080/07474946.2014.961864` | Verified DOI | Sequential controlled sensing under non-uniform action costs |
| `Deshmukh2021CompositeControlledSensing` | 2021 | Journal (`Sequential Analysis`) | `10.1080/07474946.2021.1912525` | Verified DOI + repository theorem mapping | Sequential controlled sensing for composite multihypothesis testing |
| `ChoGanKallus2024PEAK` | 2024 | Conference (`ICML` / `PMLR v235`) | `proceedings.mlr.press/v235/cho24a.html` | PMLR + arXiv abstract verified (`Cho, Gan, Kallus`) | Multi-stream nonparametric sequential composite mean testing (`PEAK`) |
| `KoningVanMeer2026AnytimeValid` | 2026 | Journal (`J. R. Stat. Soc. B`) | `10.1093/jrsssb/qkag050` | Verified DOI (`88(4):1366–1384`) | Inducing anytime-valid sequential tests from fixed-horizon tests |
| `Obradovic2024ImperfectReference` | 2024 | Journal (`J. Econometrics`) | `10.1016/j.jeconom.2024.105842` | Verified DOI | Sharp partial identification under imperfect reference tests (constrains Candidate Paper #2) |
| `Cox2025WeakIdBounds` | 2025 | Journal (`J. Econometrics`) | `10.1016/j.jeconom.2025.106111` | Verified DOI | Weak identification with parameter bounds (constrains Candidate Paper #2) |
| `Ham2026SCALE` | 2026 | **Preprint** (`arXiv:2609.28859`) | `10.48550/arXiv.2609.28859` | arXiv landing page verified (`Ham, Zhao, Jasin, Yang`) | Cost-aware selective scoring and sequential human escalation (`SCALE`; constrains Candidate Paper #2) |
| `Skiredj2026PartiallyIdentifiedTickets` | 2026 | **Preprint** (`arXiv:2611.07567`) | `arXiv:2611.07567` | Repository theorem audit (`Stage 20–21`) | Priced Bernoulli ticket sequential certification of partially identified targets |
| `DegenneSerre2026OptimalRates` | 2026 | **Preprint** (`arXiv:2612.05673`) | `arXiv:2612.05673` | Repository theorem audit (`Stage 18, 23`) | Finite-arm composite-null sequential testing optimal rates |
| `Pascal2024MendeleyFire` | 2024 | Dataset (`Mendeley Data`) | `10.17632/yghykzm4km.1` | Verified DOI + SHA-256 audit | External non-BOF multi-sensor dataset for common-mode delay-injection stress test |
| `Mueller2025FlameChemiluminescencePaper` | 2025 | Journal (`Appl. Energy Combust. Sci.`) | `10.1016/j.jaecs.2025.100345` | Verified DOI + Zenodo creator record | External non-BOF flame chemiluminescence study (`SET1`/`SET2` acquisition shift) |
| `Mueller2025FlameChemiluminescenceData` | 2025 | Dataset (`Zenodo`) | `10.5281/zenodo.14733117` | Zenodo record browsed directly (`Müller, Ersoy, Menser, Endres, Schulz`) | Public CC BY 4.0 raw flame spectra archive used in external methodological stress test |
