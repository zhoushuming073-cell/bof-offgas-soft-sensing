# Submission Checklist (*Technometrics*)

Use this checklist prior to uploading the manuscript package to the *Technometrics* ScholarOne portal.

## 1. Anonymization and Manuscript Files
- [ ] **Main Manuscript (`manuscript/manuscript_blinded.pdf`)**: Double-anonymized; contains zero author names, affiliations, grant numbers, acknowledgments, or identifying repository links. PDF metadata (`Author`, `Creator`, `Producer`) is blank.
- [ ] **Title Page (`manuscript/title_page.pdf`)**: Separate unblinded file with confirmed author names, affiliations, ORCID identifiers, corresponding author email, funding statement, acknowledgments, and CRediT roles replacing bracketed placeholders.
- [ ] **Online Supplementary Material (`supplement/supplement_blinded.pdf`)**: Double-anonymized PDF containing Sections S1–S5; zero author metadata.
- [ ] **Reproducibility Archive (`code/reproducibility_package.zip`)**: Double-anonymized ZIP archive containing all Python scripts, frozen paired-moment data, `README.md`, and `requirements.txt`; zero identifying usernames, absolute paths, or cached bytecode.
- [ ] **Cover Letter (`editorial/cover_letter.pdf` / `editorial/cover_letter.md`)**: Addressed to Editor-in-Chief Prof. Kamran Paynabar with confirmed date and corresponding author contact block.

## 2. Format, Length, and Style Compliance
- [ ] **Page Budget**: Main manuscript fits within the 30-page guideline (US Letter, 1-inch margins, 11pt serif, comfortable line spacing) with figures and tables placed inline near first reference.
- [ ] **Abstract**: Self-contained, ≤ 200 words, zero citation keys, minimal mathematical notation.
- [ ] **Keywords**: 3–6 alphabetically ordered terms with zero words repeated from the manuscript title.
- [ ] **References**: ASA author–year format (`natbib` + `asa_techno.bst`), full spelled-out journal titles, verified DOIs/URLs, zero BibTeX warnings or undefined citations.
- [ ] **Back Matter**: Includes `Supplementary Material`, `Disclosure Statement` (competing interests + Generative AI Use Disclosure), `Data Availability Statement` (including Open Government Licence v2.0 attribution for ERG/LAQN reference data), and `References`.

## 3. Figures, Tables, and Typesetting
- [ ] **Standalone Vector Figures (`figures/fig01_mechanism`–`fig06_activation_support`)**: Provided in both `.pdf` and `.eps` formats with embedded fonts, colorblind-safe/grayscale-distinguishable palette, zero clipping, zero text/curve collisions, and zero PostScript transparency warnings.
- [ ] **LaTeX Build Hygiene**: Clean compilation with zero errors, zero undefined references, zero overfull `\hbox`/`\vbox` warnings, and page-by-page visual verification of every compiled PDF.

## 4. Scientific and Ethical Verification
- [ ] **Deterministic Offline Reproduction**: `python3 -B code/reproduce_all.py` passes with assertions active and regenerates every figure and table identically.
- [ ] **Data Provenance**: Raw public dataset DOIs, licenses, and 64-character SHA-256 verification pins verified in `code/fetch_public_data.py` and Table S5.
- [ ] **Ethical / AI Disclosure**: All authors have reviewed and approved the final manuscript, Title Page, Cover Letter, and Generative AI Use Disclosure prior to upload.
