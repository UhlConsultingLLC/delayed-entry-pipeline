# Provenance log: GENIE BPC NSCLC v2.0-public

A dated record of exactly which files the NSCLC study started from, in the order they were obtained. The
settled plan: the documentation first; the clinical and genomic files only after the NSCLC settings are
decided by the study author (there is no clinical review, 2026-11-20), registered on OSF and locked.

| Date | Dataset | Version / Synapse ID | Downloaded how | Checksum manifest | Terms read (date, file) | Required citation |
|---|---|---|---|---|---|---|
| 2026-11-13 | GENIE BPC NSCLC documentation: "GENIE BPC NSCLC v2.0-public Analytic Data Guide v5.pdf" (1,122,067 bytes), `BPC_NSCLC_v2.0-public_variable_synopsis.xlsx` (149,890 bytes) and "GENIE BPC cBioPortal Variable Crosswalk_NSCLC_PUBLIC.pdf" (65,320 bytes). No patient data | NSCLC v2.0-public (release syn27056697); Documentation syn29288688 (data guide syn30557304 version 5; variable synopsis syn30557312 version 2; crosswalk syn29288708 version 2) | `scripts/download_synapse.py nsclc_v2.0 documentation`, run by the study author | `manifest_nsclc_v2.0_documentation_2026-11-13.csv`, kept with the downloaded files, outside every repository; local MD5 matches Synapse for all three files (1b345372..., 87962edb..., 451aeafe...) | 2026-11-13, `AACR_Project_GENIE_Terms of_Use.pdf` (syn50898929) | AACR Project GENIE Consortium, Cancer Discov 2017;7:818-831; GENIE BPC NSCLC v2.0-public; AACR acknowledgment, as the GENIE terms of use require (the data guide gives none; checked 2026-11-25) |
| 2026-11-23 | Main GENIE 20.0-public panel design files: `genomic_information.txt` (74,761,526 bytes) and `assay_information.txt` (38,398 bytes). Panel design only, no patient data; kept outside every repository | Release 20.0-public (syn76285058); genomic_information.txt syn76452557 version 1; assay_information.txt syn76285059 | Synapse web page, signed in as the study author | MD5 checked after download: c9702b0f601fa291256668740f3d8e4b, 279b94dafb388fea9c1a96aef39456d0 | GENIE access requirement 9606645 and click-through acknowledgment 7989508 | AACR Project GENIE Consortium, Cancer Discov 2017;7:818-831; GENIE 20.0-public; AACR acknowledgment, as the GENIE terms of use require |

The clinical (syn30358089) and genomic (syn30358098) folders have not been downloaded.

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
