# CMP execution attempt — B0 (2026-12-08)

Parent d76cefa24cdb276bb136b5aca4df7efe66af820e. Scope: only the locked priority PHM 2016 CMP, under independent_industrial_replication_preregistration.md sections 2–5. It was conditionally prioritized, not finally admitted. No model fits, no target gain/residual scoring, no synthetic data, no changes to thresholds or other candidates. Stop before dataset-specific final lock.

## Actual access attempts
Official page accessible: https://phmsociety.org/conference/annual-conference-of-the-phm-society/annual-conference-of-the-prognostics-and-health-management-society-2016/phm-data-challenge-4/ (links 39/40/44; separate wafer-stage reference derived from pre/post thickness). Web tool returned inaccessible for three ZIP links:
- https://www.phmsociety.org/sites/phmsociety.org/files/2016%20PHM%20DATA%20CHALLENGE%20CMP%20DATA%20SET.zip
- https://www.phmsociety.org/sites/phmsociety.org/files/2016%20PHM%20DATA%20CHALLENGE%20CMP%20VALIDATION%20DATA%20SET.zip
- https://www.phmsociety.org/sites/phmsociety.org/files/PHM16TestValidationAnswers.zip

Container curl -IL --connect-timeout 4 --max-time 8 returned curl (6) Could not resolve host for www.phmsociety.org, phmsociety.org, api.github.com, web.archive.org. No official bytes received; do not interpret DNS or web-tool binary limitation as globally confirmed 404. Local /mnt/data contains BOF, Hall, Zenodo and previous experiment outputs, no CMP archive. PHM new data repository homepage did not list 2016 challenge. Alternative archived URLs from https://github.com/ady95/manufacturing-ai-tutorial/blob/main/02-virtual-metrology/src/cmp_utils.py :
- https://web.archive.org/web/20180413091420id_/https://www.phmsociety.org/sites/phmsociety.org/files/2016%20PHM%20DATA%20CHALLENGE%20CMP%20DATA%20SET.zip
- https://web.archive.org/web/20180413091303id_/https://www.phmsociety.org/sites/phmsociety.org/files/2016%20PHM%20DATA%20CHALLENGE%20CMP%20VALIDATION%20DATA%20SET.zip
- https://web.archive.org/web/20180413091339id_/https://www.phmsociety.org/sites/phmsociety.org/files/PHM16TestValidationAnswers.zip
First archive tried by container, DNS blocked. Remaining two share unavailable host, not independently downloaded. No archive hash.

## Actual mirror inspection (not original archive equivalence)
GitHub connector recursive tree akangel0307/PHM-Data-Challenge master, data/2016 PHM Data Challenge: not truncated; 562 blobs, 185 numbered CSV files per train/test/validation (555 sensor files incl possible header-only files); seven other blobs (five CSV label files incl duplicated original answers, two macOS sidecars). Repo metadata MIT license; this does not establish rights to third-party competition data. Inspected sensor headers in 3 files plus first-line-only three label files (WAFER_ID,STAGE,AVG_REMOVAL_RATE). All inspected sensor headers have 25 documented fields, no batch/lot/maintenance-event ID. Used full sensor CSV retrieval for 3 files with connector, processed only machine/stage/chamber and wafer-stage identifiers; output aggregate counts, no label values.

|mirror file|Git blob SHA|rows|machine|wafer-stage keys|keys with >1 chamber within file|
|---|---|---:|---|---:|---:|
|CMP-training-004.csv|116e266cb4a7c9c1085ad211792072de487e33ef|8120|2|22|22|
|CMP-test-001.csv|60576f23a0ac8072755087a8d4fca6a74e736f1b|1051|2|3|3|
|CMP-validation-000.csv|4d2c813e6a8a3ddc3f58f52de10552a927af3712|1813|2|6|5|

Total file-local counts 10984 rows, 31 keys (sum across files, not asserted globally distinct), 30 multi-chamber keys. The remaining validation key may be split across file boundaries; do not interpret as single-chamber process. Not a random sample nor independent production count. No full mirror fetched locally, no raw SHA256 or matching against official archive. No target outcome CSV rows read; only headers.

Secondary all-file inspection published November 28 2026: https://wikidocs.net/495697 , metadata section reports all MACHINE_ID=2, MACHINE_DATA same as CHAMBER, six chambers, three traversed per wafer-stage, approximately 65.2 days, normalized proprietary measurement scales. Its raw archive loader is linked above. This is corroborative secondary evidence, not own full-data recomputation. The page also contains descriptive outcome statistics; not used for selection, no predictive gains or residuals read or calculated. No source/target gain sign is known. Official page confirms wafer-stage is the label key, not chamber. Thus a multi-machine domain is unsupported; within-stage chamber-path domain may be physically plausible but does not supply independent lots/maintenance units. Treating each chamber as an independent scoring unit duplicates wafer-stage labels. File numbering, time blocks, counter resets and repeated wafer frames are not independently documented physical groups. No authoritative lot/maintenance mapping located. Cannot verify >=5 qualifying 10-row units + 3 separate source validation units + >=4 target clusters (or small K=4). Reference precision/units, permission, data completeness and chronology also remain unresolved.

## Execution and adjudication
B0, not F0/F1/F2: data qualification blocked. H0-B, H1, H1L not evaluated (NA); completed composition comparisons 0, not a zero-event result. No fabricated roles, no final lock, no predictions or target unlock. Do not lower K/m, use wafer-stage as a ten-row unit, partition calendar windows, or move to a different dataset in this task. To unblock require the original ZIPs (or provenance-verified archival copies and permitted use) AND independently documented wafer-to-production lot/maintenance activity mapping with genuine comparable domain and adequate disjoint units. If mapping cannot be obtained, the public CMP dataset is ineligible for this preregistered design even if downloads become available. No G1/Q2 claim. Preserve BOF descriptive results unchanged. No main/frozen/competition changes.
