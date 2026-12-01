# Git history rewrite, 2026-12-01

On 2026-12-01 the repository history was rewritten with `git filter-repo --invert-paths --path Data/maia_scores.csv`, and `main` and `prereg-inventory-correction` were force-pushed.

**Why.** `Data/maia_scores.csv` held per-participant MAIA questionnaire scores. It was committed in the initial commit and untracked on 2026-11-29 (old `a225755`, new `7dc1c41`; see `Preregistration/deviations.md`). Earlier commits still exposed it. The PI approved the rewrite.

**What changed.**
- That one file was removed from every commit.
- Every commit hash changed, because the file is in the first commit.
- No other file, commit message text, author or date changed.
- The tree at the tip of `main` is identical before and after: tree `8990d08`.
- All 133 commits are kept.
- filter-repo rewrote abbreviated hashes inside commit messages to the new ones.

**Hashes in documents.** Hashes cited inside files (the deviation logs, the results write-ups, script headers) and in the OSF registrations are the **old** hashes. They are left as written, because that is what was cited at the time. Use the table below to find the matching commit. For example, the localizer plan v1.0 registered on OSF p5ztc as `d29136b` is now `956ec70`. The file contents at each commit are unchanged, except that `Data/maia_scores.csv` is absent.

| old | new | subject |
|---|---|---|
| `aa0752b` | `6b32acb` | Initialize reproducible analysis repository |
| `7bb75a7` | `81e5063` | Add OSF registration draft (secondary-data template) |
| `7472481` | `015c8c4` | Add copy-paste OSF template answers; sole-author sign-off |
| `39ffa27` | `2490806` | Lock license/foreknowledge selections; add Linux analysis handoff |
| `f46033c` | `a38a94c` | Genericize dated parsing examples; record public-release sweep |
| `6113182` | `dc71407` | Correct the imaging inventory and verify the registered first-level inputs |
| `fbd848a` | `a15dc64` | Drop accidentally committed __pycache__; ignore python cruft |
| `b559ac2` | `f747957` | Add the single-run decision rule and sensitivity analysis S3 to the §4 draft |
| `710faf8` | `0859696` | Register the four methods decisions: two-model split, adaptive H1, clipping, reinstatement |
| `4a96c40` | `8c36301` | Rewrite the preregistration body to v0.2: corrected sample, three models, reversed awarene |
| `6b19d03` | `ff2baa3` | Prereg v0.3: H6 two-sided extension, explicit no-baseline rule, post-gate physio Ns; sync  |
| `684d1b5` | `8e914da` | Handoff addendum: sub-082/104 exclusion history and re-inclusion path |
| `f872224` | `cce4213` | Merge main: keep the 2026-08-21 sub-082/104 addendum, marked resolved by v0.2 |
| `4aae7cd` | `bcf0fa7` | Fix three physio-pipeline bugs and rebuild the affected physio rows |
| `bd88f7f` | `59fc554` | Add Siemens PMU respiration as a fallback RVT source (18 runs) |
| `fd8fd19` | `4b504e2` | Prereg v0.4: recovered physio coverage; PMU RVT as robustness-only S2b; TOST on H2 subset |
| `83435e1` | `0011775` | Prereg v0.5: CAREN network x region ROI masks; fixed H1 inference set |
| `ba73162` | `e4fa55e` | Prereg v0.5: add H7 between-network coupling (paced vs free; aware vs unaware) |
| `97c179e` | `4711f86` | Regenerate csf/white_matter confounds from the fMRIPrep derivatives of record |
| `c94cd0c` | `74314c0` | Prereg v0.6: H3 precision-weighted at N = 45; S7; graded-awareness exploratory |
| `2df5ddc` | `a304182` | Record that ROI mask files are never published; correct H3 aware-trial loss wording |
| `0b7420d` | `ca89ba3` | Prereg v0.7: joint two-run first level for H3; fix design-QC standard errors |
| `50686b0` | `983e60f` | Prereg v0.8: confirmatory H5 TOST on H3; commit corrected design QC |
| `97927e1` | `026dc85` | Mark the plan final for OSF registration; complete the disclosure fields |
| `f98cb80` | `48eb83e` | Record that plan v0.2-v0.8 postdate OSF registration swc7p; add deviations log |
| `65fd82b` | `2daa19e` | OSF update text: replace 'before freezing' wording with 'before this update' |
| `11de9cf` | `fad4e32` | Record the approved OSF update to swc7p (2026-11-26); lift the fitting gate |
| `937d263` | `486bcda` | GLM: pre-fit verification, first-level pipeline, implementation notes |
| `474f7c3` | `ede712d` | GLM: group-level (nilearn permutation, FSL FLAME 1 + GRF), H7 connectivity, H5 TOST and re |
| `099a336` | `4adbe4b` | GLM: exploratory Model A-g first level and batch runners (before any group result) |
| `33c96fd` | `07c11bb` | GLM: write images as float32 (inverse_transform inherited the uint8 mask header); guard ag |
| `96548d1` | `16b72b2` | Log exploratory two-sided aware-vs-unaware analysis (E1) before running it |
| `e746745` | `76cf38b` | Exploratory E1 result: aware vs unaware, two-sided, H3 masks |
| `7f0a123` | `68ee27d` | Results: H3 (FLAME), H7 coupling, exploratory Model A-g |
| `bd3123d` | `54008c2` | Results: H1 and H2 primary |
| `ef4cbc9` | `3fe35bd` | Results: H4 and H6 primary |
| `c6b480b` | `104cd4e` | Group ROI tests: compute the observed t map directly (same p-values, ~10x faster) |
| `b95184e` | `3736105` | Results: all registered analyses, H5 descriptive comparisons, reliability; RESULTS_SUMMARY |
| `f7a6dad` | `f68ad47` | Log and script exploratory E2: whole-brain maps of the physiological regressors |
| `02c705f` | `7dbf005` | Log and script exploratory E3 (change vs No Change; awareness in change mask), E4 (TFCE),  |
| `9e298e8` | `5fddb47` | Exploratory E5 result: Bayes factors in the H3 masks |
| `bcfc9e0` | `f34c8be` | Exploratory E2 results: whole-brain maps of RVT and net PetCO2 regressors |
| `a92b2c4` | `0a4dafb` | Exploratory E4 results: TFCE aware vs unaware, null in both tails |
| `328d5eb` | `1b9f4c0` | Exploratory E3 results: change vs No Change null; E3b mask empty so not tested |
| `c7a610f` | `896b208` | Exploratory E6 (change vs No Change in H3 masks, null) and exploratory results in the summ |
| `f406a29` | `db12d6c` | Log exploratory E7 (FIR transient response to the pacer change) before fitting |
| `cc8cfae` | `cee100c` | Exploratory E7 results: no transient response to the pacer change in the H3 masks |
| `4149052` | `7a49b51` | Log exploratory E8 (report-period decision signal) before fitting |
| `3293cc7` | `2988139` | Exploratory E8 results: report period null for change vs No Change |
| `901bb30` | `f624e03` | Log exploratory E9 (H6 ACC response and confidence) before extracting imaging values |
| `9565ed2` | `8b3cfa9` | Exploratory E9 results: the H6 ACC response does not track confidence |
| `bda9a05` | `375cc99` | Log exploratory E10 (rating-period Faster vs Slower: report or stimulus) before fitting |
| `e21a104` | `5d5b10d` | Exploratory E10 results: E8's rating-period Slower > Faster effect is not epoch carry-over |
| `279244b` | `72a141a` | Draft localizer analysis plan (v0.1), written blind to localizer BOLD |
| `753b47d` | `5f1d2b0` | Localizer plan v0.2: PI decisions (addendum to swc7p; primary fROI rule Intero > Extero; I |
| `334d0c1` | `ce41b46` | Localizer step 1: behaviour, physiology and design QC before registration |
| `0e165c3` | `601d89e` | Localizer plan v1.0 (plan of record) and OSF swc7p addendum text |
| `d29136b` | `956ec70` | Localizer: separate linked OSF Secondary Data Preregistration (replaces the swc7p addendum |
| `d652979` | `1f4772d` | Localizer prereg text: record the freezing commit (956ec70) |
| `1ea93f9` | `f91825e` | Localizer prereg text: fix the freeze-commit line |
| `6c7ef65` | `1db6605` | Localizer prereg text: no prior publications (PI) |
| `ed544dd` | `a90b2bb` | Localizer prereg text: keep the no-localizer-dissemination line |
| `04e0531` | `ed3f300` | Localizer prereg text: sample size, rationale, start and stopping rules |
| `0ddd7ef` | `5941f4e` | Localizer prereg text: Indices section |
| `9f1259f` | `01a499c` | Localizer prereg text: Transformations section |
| `43d7b24` | `2dcc89d` | Localizer prereg text: data inclusion and exclusion section |
| `0281dba` | `23b9f47` | Localizer registration approved: OSF p5ztc; add localizer deviations log |
| `400f1c8` | `f94591d` | Localizer stage A: implementation notes (before any statistic), nuisance sheets and shared |
| `2753714` | `5494bca` | Localizer stage A: first-level script and design verification (102/102 runs pass) |
| `c36230a` | `f701ebe` | Localizer stage A: group script; set sizes added to the notes (before any group statistic) |
| `11a7f4e` | `1af514f` | Localizer stage A results: L1 supported (Intero < Extero, breathing-robust), L2 peak-level |
| `87a8be9` | `7a21ded` | LOCALIZER_RESULTS: note L1 direction matches Farb et al. 2023 eNeuro (not a reversal) |
| `03ef477` | `0361b43` | Localizer stage B: implementation notes and deviation-log readings (before any fROI or sta |
| `9256d49` | `67d69e8` | Localizer stage B: fROIs, L4 gate, 4 mm breathing refit, T1/T3b/T3/T2 and exploratory rule |
| `7f89c6c` | `4a3f8e1` | Localizer descriptive figures: conditions vs Rest, pairwise contrasts, ROI condition means |
| `31db681` | `7fc1947` | Log exploratory physio-corrected localizer maps before running |
| `3bb6b75` | `1351e39` | Exploratory: RVT- and PetCO2-corrected localizer maps vs base in same participants |
| `a247228` | `ce5219c` | Stage C1: log behavioural/physio definitions before running; expose QC belt helpers |
| `3ae7ee9` | `519d4c9` | Localizer stage C1 (exploratory): breath tracking, pacer adherence in both tasks, relation |
| `019ea39` | `0f560fd` | Log exploratory no-CSF/WM-regressor localizer sensitivity before running |
| `9228853` | `817371b` | Stage C2: connectivity implementation notes, deviation-log readings and scripts (before an |
| `ddd02b5` | `9a398bd` | Exploratory: localizer maps without CSF/WM nuisance regressors vs registered model |
| `dac74d5` | `e0dce2c` | LOCALIZER_RESULTS: drop empty COper row |
| `cec9af3` | `4014b8a` | Localizer stage C2 (exploratory): network and background FC, gPPI, T5, physio and global-s |
| `200a864` | `a50ae97` | Stage C3: implementation notes, deviation-log readings and T4 / respiratory-phase scripts  |
| `59e8cdf` | `4d6b689` | Localizer stage C3 (exploratory): T4 pattern expression, decoding, crossnobis RSA, insula  |
| `7ac8346` | `9ba1735` | E11 (exploratory): log CSF/WM-vs-paced-free nuisance check before running |
| `306beec` | `1cf91fa` | RESULTS_SUMMARY: localizer summary; E11 CSF/WM regressors are paced-vs-free locked (H1 con |
| `6f6268d` | `01959de` | Exploratory: log circle-tracking press recovery (censored KM) and reliability gate before  |
| `3daf6a4` | `1110002` | Circle-tracking press check: log stores the last key, not the first; measure invalid, gate |
| `4f8757c` | `94519dd` | Log descriptive response/adherence summary by localizer condition |
| `751deb9` | `79ac5db` | Descriptive: localizer response and adherence quality by condition |
| `93837bb` | `e1380c3` | E12/E13 (exploratory): log before running; E12 Step 0 adherence gate fails, Steps 1-3 not  |
| `3e55705` | `438fc11` | Exploratory Q1 (cortical gradients, tier A) and Q4 (reframed breath-tracking model): log b |
| `932d7fa` | `1e8e632` | E13 (exploratory): decoder results as logged; log post-hoc label-free LSS check before run |
| `58a94df` | `bcb59fa` | E13 post-hoc label-free LSS check; RESULTS_SUMMARY: E12/E13 section; E13 figure |
| `5a327eb` | `998b913` | E12: log PI post-hoc override of the Step 0 gate; Steps 1-3 to run as specified (no E12 br |
| `032e1c8` | `57ca987` | E12 Steps 1-3 (post-hoc override of the gate): adherence modulator null in H1 masks; ridge |
| `887812b` | `040ad3f` | Exploratory Q1 (cortical gradients) and Q4 (reframed breath-tracking model): results as lo |
| `aafc71b` | `5995170` | Log exploratory depth-ratio x C1 analysis before running (no intercept or slope computed); |
| `53603b7` | `8eba8a6` | Exploratory depth-ratio x C1: results as logged; post hoc notes; figure |
| `2217c20` | `7a87199` | E14 (exploratory, behaviour only): log the report-evidence analysis before any model is fi |
| `af854d4` | `962f7ca` | E14 (exploratory, behaviour only): report-evidence results as logged |
| `9116e7b` | `a720101` | Localizer SVM transfer (exploratory): log before any outcome statistic; Step 0 label-free  |
| `e776801` | `31b08bc` | Localizer SVM transfer (exploratory): results as logged; post hoc count note |
| `aeb5552` | `ea9ef1c` | E15 (exploratory): log free-epoch confidence and SVM-score tests before any fit |
| `3bd12f1` | `c74ec18` | E15 (exploratory): free-epoch judgements and the brain, results as logged |
| `3f11afe` | `af7f707` | Cross-task identity (exploratory): log paced-free vs C5 own/other analysis before any corr |
| `72bc02a` | `7f6cc14` | Cross-task identity (exploratory): results as logged; post hoc notes; figure |
| `02630c5` | `3f49fc7` | E16 (exploratory): log the arousal analyses before any outcome statistic; label-free check |
| `1ed6e3d` | `734103e` | E16 (exploratory): arousal results as logged; post hoc notes |
| `f57ce01` | `51c90d6` | E17 (exploratory): log awareness x time FIR before any fit; label-free design QC |
| `7202dff` | `5e4598c` | E17 (exploratory): awareness x time FIR results as logged; figure |
| `69bf424` | `fc1f81d` | E18 (exploratory): log MAIA subscale analysis before any brain value; label-free checks |
| `43f3c32` | `fb9b5a7` | E18 (exploratory): MAIA subscale results as logged |
| `07a0bc7` | `9e2a862` | E16c (post-hoc): log same-sample H2 check before running |
| `4d37426` | `5824e79` | E16c (post-hoc): same-sample H2 check results as logged |
| `4c8ac6a` | `d347fdc` | LOC-F (exploratory): log free-epoch vs localizer analysis before any outcome value; label- |
| `a365c7f` | `db111bd` | LOC-F (exploratory): free epochs vs the localizer, results as logged |
| `1a5441c` | `1a53562` | E19 (exploratory): log questionnaire analysis before any outcome association; Phase-1 stru |
| `eab1975` | `2d0e56e` | E19 (exploratory): questionnaire x outcome results as logged |
| `a225755` | `7dc1c41` | MAIA: reverse item 10 (Not-Distracting); stop tracking per-participant maia_scores.csv |
| `43a7616` | `b073f82` | MAIA correction: E18 Not-Distracting rows re-run; docs note maia_scores.csv is local only |
| `475ad06` | `7f613c3` | Log LOC-G (exploratory): within-person block-level breathing model, before any block beta |
| `9e28e32` | `f898605` | LOC-G (exploratory): block-level breathing model results as logged |
| `f220e7f` | `5362b45` | Log E20 (exploratory): awareness/confidence at equal breathing depth, arousal-hit-depth; b |
| `cc53c1a` | `3bf2d5e` | Log LOC-H (exploratory): quantitative comparison with Farb et al. 2023, before any refit |
| `656e5a1` | `670b0e6` | E20 (exploratory): awareness/confidence at equal breathing depth; arousal-hit-depth, as lo |
| `8b72b07` | `741e4c0` | LOC-H: quantitative comparison with Farb et al. (2023) |
| `246f2c4` | `f1f1537` | Log LOC-I: LOC-G block-level breathing model on the 2023 localizer |
| `63f016f` | `c3961f6` | LOC-I results: block-level breathing model on the 2023 localizer |
| `19ff808` | `abd77d5` | LOC-J: log exploratory HR/regularity block models and parcel maps before brain values; pul |
| `53319ba` | `aec9c03` | LOC-J results: Match < Intero/Extero survive HR, regularity, pulse amplitude and PetCO2; p |
