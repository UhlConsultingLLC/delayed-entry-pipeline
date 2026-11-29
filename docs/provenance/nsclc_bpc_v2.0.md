# Provenance log: GENIE BPC NSCLC v2.0-public

A dated record of exactly which files the NSCLC study started from, in the order they were obtained. The
settled plan: the documentation first; the clinical and genomic files only after the NSCLC settings are
decided by the study author (there is no clinical review, 2026-11-20), registered on OSF and locked.

| Date | Dataset | Version / Synapse ID | Downloaded how | Checksum manifest | Terms read (date, file) | Required citation |
|---|---|---|---|---|---|---|
| 2026-11-13 | GENIE BPC NSCLC documentation: "GENIE BPC NSCLC v2.0-public Analytic Data Guide v5.pdf" (1,122,067 bytes), `BPC_NSCLC_v2.0-public_variable_synopsis.xlsx` (149,890 bytes) and "GENIE BPC cBioPortal Variable Crosswalk_NSCLC_PUBLIC.pdf" (65,320 bytes). No patient data | NSCLC v2.0-public (release syn27056697); Documentation syn29288688 (data guide syn30557304 version 5; variable synopsis syn30557312 version 2; crosswalk syn29288708 version 2) | `scripts/download_synapse.py nsclc_v2.0 documentation`, run by the study author | `manifest_nsclc_v2.0_documentation_2026-11-13.csv`, kept with the downloaded files, outside every repository; local MD5 matches Synapse for all three files (1b345372..., 87962edb..., 451aeafe...) | 2026-11-13, `AACR_Project_GENIE_Terms of_Use.pdf` (syn50898929) | AACR Project GENIE Consortium, Cancer Discov 2017;7:818-831; GENIE BPC NSCLC v2.0-public; AACR acknowledgment, as the GENIE terms of use require (the data guide gives none; checked 2026-11-25) |
| 2026-11-23 | Main GENIE 20.0-public panel design files: `genomic_information.txt` (74,761,526 bytes) and `assay_information.txt` (38,398 bytes). Panel design only, no patient data; kept outside every repository | Release 20.0-public (syn76285058); genomic_information.txt syn76452557 version 1; assay_information.txt syn76285059 | Synapse web page, signed in as the study author | MD5 checked after download: c9702b0f601fa291256668740f3d8e4b, 279b94dafb388fea9c1a96aef39456d0 | GENIE access requirement 9606645 and click-through acknowledgment 7989508 | AACR Project GENIE Consortium, Cancer Discov 2017;7:818-831; GENIE 20.0-public; AACR acknowledgment, as the GENIE terms of use require |
| 2026-11-29 (UTC; 2026-11-28 local time) | GENIE BPC NSCLC clinical files: 8 files, 27,046,983 bytes | NSCLC v2.0-public (release syn27056697); clinical folder syn30358089; every file version 2 | `scripts/download_synapse.py nsclc_v2.0 clinical` with `--settings settings/nsclc_bpc.yaml` and the settings lock, under the study author's account, 02:19:57-02:20:06 UTC: after the registration (2026-11-27 22:28 UTC) and the settings lock (2026-11-28 20:07:48 UTC) | `manifest_nsclc_v2.0_clinical_2026-11-28.csv`, kept with the downloaded files, outside every repository; local MD5 matches Synapse for all 8 files | 2026-11-13, `AACR_Project_GENIE_Terms of_Use.pdf` (syn50898929); access requirement 9606645 | AACR Project GENIE Consortium, Cancer Discov 2017;7:818-831; GENIE BPC NSCLC v2.0-public; AACR acknowledgment, as the GENIE terms of use require |
| 2026-11-29 (UTC; 2026-11-28 local time) | GENIE BPC NSCLC genomic files (cBioPortal format): 48 files, 24,953,472 bytes | NSCLC v2.0-public (release syn27056697); genomic folder syn30358098; every file version 2 except `meta_study.txt` (version 3) and `tmb.tsv` (version 1), as the release list says | As above, `genomic`, 02:20:14-02:20:26 UTC | `manifest_nsclc_v2.0_genomic_2026-11-28.csv`, kept as above; local MD5 matches Synapse for all 48 files | As above | As above |

Each folder also holds the Synapse client's own `manifest.csv` and `synapse_metadata_manifest.tsv` (the genomic
`case_lists` folder has its own `manifest.csv`); no reader uses them.

## Registration and lock

The settings' `study.registered_plan` points here, so the link stays out of the file that is registered and
locked. The settings file's SHA-256 as registered must equal the one in the settings lock
(`settings_lock.json`), and both are dated before the clinical and genomic files are downloaded.

| Date | Step | Link or file | Pipeline version | SHA-256 of `settings/nsclc_bpc.yaml` |
|---|---|---|---|---|
| 2026-11-27 | OSF registration of `settings/nsclc_bpc.yaml` and `docs/nsclc_settings_review.md` | https://osf.io/bygej | 0.4.1 (tag v0.4.1, commit ddfe211) | EE9A64A276065E09671191026171336287F22F108F07D610E819A47441CFE412 |
| 2026-11-28 | Settings lock (`lock-settings`) | `settings_lock\settings_lock.json` in the NSCLC work folder | 0.4.1 | EE9A64A276065E09671191026171336287F22F108F07D610E819A47441CFE412 |

The questions document as registered has SHA-256 052598DC2D09D0E32ED2383C790FDD17FC53C6A203A540A3E0E78534C42F2D75.
OSF's stored copies of both files were checked against these hashes on 2026-11-28.

## Check after downloading

Run on 2026-11-29 (UTC), before any outcome was read, with
`python -m delayed_entry.adapters.genie_bpc.check_download` and the settings lock.

- **First run: 2 FAIL.** Both were differences between the released files and the release's own documentation,
  not changes to the registered settings:
  - `cpt_report_post_last_alive` (a report after the last known alive date) is listed in the variable synopsis
    but is not in `cancer_panel_test_level_dataset.csv`. The adapter's NSCLC spec now lists it as absent
    (`raw_files.yml`, `absent`), so it reads as blank. A report is then marked as after follow-up's end only
    when it came after death (`cpt_report_post_death`, which is in the file). For every other first report the
    source doesn't say, so the screen keeps the patient and counts them, and the run checks each patient's time
    at risk from the times themselves, as it does for any source without the flag.
  - Cigarette use at diagnosis (`ca_lung_cigarette`): the data guide and synopsis spell one level "Former user
    (quit <1 year)", and the file spells it "Former user (quit < 1 year)". The registered settings merge the
    documented spelling into Current ("quit under a year ago"). Read as written, those patients would have
    counted as missing smoking. The adapter now reads the file's spelling as the documented one
    (`cohort.yml`, `release_spellings`). The settings file is unchanged and still has the registered SHA-256.
  - Both are reported by the check as items to read, never passed silently. A column listed as absent that a
    file does have, or any other unlisted spelling, still stops the check.
- **Rerun: PASSED, with 6 items to read** (86 passed, 0 failed, 2 skipped: the two checks on other primaries of
  this cancer, which no running analysis reads). The six:
  - the absent column and the respelled level (above);
  - the panels that don't read EGFR, KRAS and ALK are only the three hotspot panels (UHN-48-V1, UHN-50-V2,
    VICC-01-SOLIDTUMOR), as question 6 expected: no capture panel is among them;
  - `report_has_panel`: fewer than 11 report rows have no panel file (their tumors fail the genotype rule);
  - `call_gene_on_panel`: some calls are in genes their panel's file doesn't list (the data guide warns that
    gene names can differ between sources); the calls in the groups' genes are all on panels that list them;
  - `other_cancer_flag_blank`: fewer than 11 non-index cancers have a blank index flag.
- **Transcripts (section E):** every BRAF, EGFR, ERBB2, KRAS and MET row is on the expected transcript.
- **Each group rule's matches (section I):** every rule matches at least one call.
- **Checked by eye, before any outcome was read** (counts from 1 to 10 shown as "<11"):
  - ALK, ROS1 and RET fusion descriptions: every one names a second gene, except ROS1's intragenic rows (both
    spellings, which the rule excepts by exact text) and the description "GENE-INTERGENIC" (ALK-INTERGENIC,
    ROS1-INTERGENIC, RET-INTERGENIC), in fewer than 11 rows each. Those name no second gene, and the rules don't
    except them. Excepting them too would move no eligible patient
    between groups (checked on the outcome-blind tables), so the rules stand as registered.
  - None of the eight drugs missing from the data guide's August 2022 list (capmatinib, tepotinib,
    selpercatinib, pralsetinib, larotrectinib, sotorasib, adagrasib, dacomitinib) appears in the regimen file.
  - MET calls near exon 14 (codons 963-1010), by class: Splice_Site 36 (all written `p.X..._splice`),
    Missense_Mutation 21, Intron 12, and fewer than 11 each of Splice_Region, Frame_Shift_Del and
    Frame_Shift_Ins; no in-frame deletion or insertion spans codon 1003. No rule was changed.
  - Sequencing year: fewer than 11 of the index cancers' reports fall outside 2014-2017, and none of the
    patients' lowest-numbered reports does, as `study.cancer`'s note expects.

## Screen and its review

Screened on 2026-11-29 (UTC) with `python -m delayed_entry screen` (no outcome value read), and the readiness
report reviewed in full before the plan lock:
- Ready 9, missing 0, warnings 0, and 31 items under "deviations required", all of them the registered settings'
  own effects (notes, the described-only group and the smallest-group rule); nothing blocks.
- The screen's eligible count and group sizes stay in the readiness report in the work folder, not here: the
  run's checks that need outcomes can exclude more patients, and then the screen's counts beside the published
  ones could give a small count away by subtraction. The smallest-group rule (30 patients) describes ALK fusion,
  which has fewer than 30, in every analysis, as `smallest_group.if_short` says ("describe"). Other recognized driver is described only, as
  `genotype.described_only` says. EGFR common and KRAS mutant are compared with No recognized driver.
- Question 4's trigger is not reached: fewer than 11 eligible patients match two groups through calls in
  different genes.
- More than 5% of eligible patients lack an adjustment variable, so the adjusted and weighted models use
  multiple imputation, as `missing_data.imputation_model` says.
- Every eligible patient's first report has no record of whether it came back after follow-up ended, because of
  the absent column (above); the run checks each one's time at risk from the times.
- No settings change was needed, so the plan is locked on the registered settings.

## Running the analysis

| Date (UTC) | Step | Pipeline version | Result |
|---|---|---|---|
| 2026-11-29 02:40:52 | Plan lock (`lock`), plan version 1, by the NSCLC study author | 0.4.2 (commit fa3a848) | plan.md f722779ac55879f15af669551fe2a166e69aefacd932e3f19d6a0586372e13c4; plan.yaml 5654b05555678c885f8f7a676151d80f1f504e1a73d6b2edd8c04b565f932f4d; settings.yaml ee9a64a276065e09671191026171336287f22f108f07d610e819a47441cfe412 (the registered SHA-256) |
| 2026-11-29 02:41-03:59 | First run (`run`) | 0.4.2 | Every check and gate verdict passed, but the outputs were withdrawn unused (below) |
| 2026-11-29 | Second run | 0.4.3 (commit a11c234) | Stopped before it finished, once the review found the other two problems (below) |
| 2026-11-29 04:47-06:06 | Final run (`verify-lock`, then `run`) | 0.4.4 (commit d7efdcd) | Lock matches; every check passed, with one warning (below); the safety gate passed and published 13 files to `delayed_entry_outputs\nsclc_bpc` |

- **Why the first run's outputs were withdrawn.** A review of the gated outputs, before any were used or
  published, found three ways a small count could be worked out. None was a wrong estimate:
  - The run report printed the readiness screen's counts. The run's time-at-risk check excluded fewer than 11
    more patients after the screen, so the screen's eligible count beside the published one would give that
    number away by subtraction. 0.4.3 leaves the screen's counts out of the run report whenever the run
    excludes patients after the screen. The counts stay in the work folder's readiness report and plan.
  - Survival at fixed times was published for curves that aren't drawn. With the group's size, a point on a
    curve can pin a small number of deaths or of patients not yet entered. 0.4.4 shows these points only
    on the primary analysis's published curves. None is published here, so 203 estimates are left blank;
    medians, RMST and the contrasts stay.
  - The All patients estimates were published in the analyses that hide a group's size (S2, SA1, SA7). With
    the other groups' estimates, they could give that size away. 0.4.4 leaves them out (18 estimates).
- The withdrawn outputs are kept in the work folder (`withdrawn_first_run_outputs_2026-11-29`) and never leave
  it.
- **The final run against the first.** Every other published table, the figure and every check's verdict are
  the same as the first run's. The only changes are the newly blank rows and the report's added notes and gate
  lines. Checked file by file, and row by row in estimates.csv and bias.csv.
- **The one warning:** at 3 years, ALK fusion's corrected risk set has fewer than 20 patients (the stability
  rule's size), so its RMST is read with that in mind. ALK fusion (29 patients) is described in every analysis,
  not compared, as the smallest-group rule says.
- **No deviation from the registered settings or the locked plan.** The 0.4.3 and 0.4.4 fixes change only what
  is published, never how anything is estimated. The two reading fixes after the download (above) are disclosed
  here and in the study's limits.
