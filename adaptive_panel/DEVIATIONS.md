# Decision record and limitations

This is a reconstruction of the analysis chronology for a private research draft. Do not edit [the original lock](PROTOCOL.md) to make it agree with later findings.

## What was fixed and when

1. The older cross-device BOF project and the earlier finite-panel draft had already examined the ten competition heats and historical UCI applications. Those data cannot serve as independent validation of the new method. The original no-go assessment for a claim of transferable furnace prediction is not reversed.
2. The primary urban CO schema, chronological split, feature pairs, eligibility and ridge fitting convention were internally fixed in [AIR_PROTOCOL.md](evidence/AIR_PROTOCOL.md), SHA-256 `ffb34131226f002074ce9b0790b4af5ae3110d412d83e968f37634274410c589`. The separately authored [decision lock](PROTOCOL.md) is preserved from commit [9146ad3](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/9146ad3bab5ff7bef17c91d1abbb0842a9c9a287). It identifies the rule chosen without using the fitted urban moments. This is an internal design record, **not public preregistration or a fully blinded analysis**.
3. The subsequent implementation in this directory and the English manuscript were made by an analyst with access to the outcomes. The lock, not the chronology of this software implementation, is the basis for distinguishing the prespecified decision from exploration. Independent checks refer to different algorithms or raw-data refits; they are not independent studies, blind adjudication or outside peer review.
4. The [chamber](evidence/MOX_PROTOCOL.md) and [London](evidence/LONDON_PROTOCOL.md) primary constructions were specified before their respective fits. Neither was named as the primary panel in the original lock. London was introduced after seeing the unexpectedly uniform alignment in A and B. The [London conversion](evidence/LONDON_SENSITIVITY.md) was introduced after observing voltage offsets and severe transfer failure; it cannot replace the initial comparison.

## Locked calculation and additions

| Component | Implementation and status |
|---|---|
| Primary design | A, 24 eligible weeks, four calibration weeks, all 10,626 subsets equally weighted; compare the first four versus the remaining 20 separately. Primary allowance is 1% of each week's baseline MSE. At least eight omitted breaches is the first event for which fixed rank one meets a 1/5 worst-case budget. These are mathematical choices, not a plant specification or power calculation. |
| Choice | Maximize the sum of the four ranks over all 35 positive nondecreasing tables, then break ties lexicographically. Maximize risk over unknown sign totals and orders. Exactly one table is feasible: 1111, also the strongest admissible constant. Apply it unchanged at zero and 5%; retain the null result. |
| Planned comparisons | Eight distinct rules: baseline, half, full, mean-gain, minimax, cap alone, capped mean-gain, capped minimax. The locked adaptive winner and the best admissible fixed rule coincide; they are not counted as two empirical successes. |
| Historical reproduction | Whole-heat, fixed-split SNV ridge BOF moments in both directions and both outcomes with k=2, no refitting. Gas-array and turbine fits reconstructed from their published archives. Their history, scale and sample design remain separate. |
| Theory after the lock | First-relaxation exchange proof, unrestricted deterministic atoms, conditional and mean refinements, monotone ceiling characterization, randomized LP and additional counterexamples. These concern mathematical choices, not new independent data. |
| Retrospective diagnostics | Explicit replay of 1112 (infeasible at the locked positive-tolerance budget), additional tolerance levels for historical data, full chronological sweeps, known-d profiles, sign strata and labeled-record budgets. The 2013–14 turbine variant reuses a held-out year. The 110 chronological splits across A, B, C and converted C do not have the uniform-subset guarantee. |

## What would invalidate the interpretation?

- A decision table chosen after looking at the omitted outcomes, a label-dependent eligibility rule, or deliberate selection of convenient weeks changes the sampling premise. A known population adverse count is generally unavailable without the very labels being withheld. A chronological prefix, a random subset and an independently randomized policy seed are three different experiments.
- The strict event counts unit loss beyond a fixed fraction of baseline **MSE**. Regret and mean gain are separate summaries. An unchanged count can coexist with a different selected mixture; increasing the allowed loss can change the decision and increase events. Never infer physical safety, guaranteed benefit or future coverage.
- The actual criterion weights units equally. Distinct four-week draws of A require 351–664 retained hourly reference pairs, not exactly four labels. A design weighted by cost, missingness or site availability requires new probabilities. The A tail was structurally uninformative and no alternative primary endpoint was substituted.
- There is no fresh BOF validation in this package. Absolute gas units and one heat's time base remain unresolved. Public sensor experiments cannot establish industrial accuracy, a causal instrument effect or a physical transport delay. No raw BOF redistribution right is asserted.

## Publication boundary

Before submission, the authors should check the mathematics against the nearest full texts, authorize any data or derivative release, verify all references and licenses, and complete authorship, contribution, funding, conflict, data-access and AI-use declarations under the selected journal's current policy. AI assistance was substantive in the research, implementation, checking and drafting of this candidate; do not describe it as language editing only. No author has been assigned or represented as having endorsed the paper. Journal category, year, institutional recognition and peer-review outcome are distinct.
