# NSCLC settings: the questions and their answers

Status: **decided 2026-11-24, by the study author, with no clinical review.** Drafted 2026-11-13. This document and
the settings file are registered on OSF, and the settings file is then locked, before the clinical and genomic files
are downloaded; the registration's link is in the provenance log, which is published in the study's repository,
with the dry run, once the settings file is locked.

The settings file is `settings/nsclc_bpc.yaml`, registered with this document. Every choice in it has a
source; this document lists the choices put as numbered questions, with the draft's answer, the alternatives
and the decision. The answers are in the settings file (value, `made_by` and `source`), which is locked
(`python -m delayed_entry lock-settings`) before the clinical and genomic files are downloaded.

Each cited source was checked by 2026-11-24 against the publication itself, or only against its abstract where the
settings file says so. The exceptions are Ellis et al. 2014, named through two open reprints of its table, and the
NCCN guidelines, named in question 1's alternatives only and no longer cited.

The study author's provisional answers, with the evidence, are in the dry run (`docs/nsclc_review_dry_run.md`,
published after the settings are locked).

Abbreviations: NSCLC, non-small cell lung cancer; CRC, colorectal cancer; AACR, American Association for Cancer
Research; GENIE, Genomics Evidence Neoplasia Information Exchange; GENIE BPC, the BioPharma Collaborative of AACR
Project GENIE; OSF, Open Science Framework; DFCI, Dana-Farber Cancer
Institute; MSK, Memorial Sloan Kettering Cancer Center; VICC, Vanderbilt-Ingram Cancer Center; UHN, University Health
Network (Toronto); RMST, restricted mean survival time (months alive within a set horizon); HR, hazard ratio; MSI/MMR,
microsatellite instability or mismatch repair deficiency; PD-L1, programmed death-ligand 1; CAP/IASLC/AMP, the College
of American Pathologists, the International Association for the Study of Lung Cancer and the Association for Molecular
Pathology (the lung cancer molecular testing guideline's authors); NCCN, National Comprehensive Cancer Network; SA, a
sensitivity analysis; S2 and S3, secondary analyses; NGS, next-generation sequencing; FISH, fluorescence in situ
hybridization; IHC, immunohistochemistry; TCGA, The Cancer Genome Atlas; FDA, US Food and Drug Administration; NDA,
new drug application; ICD-O-3, International Classification of Diseases for Oncology, third edition; NCBI, US National
Center for Biotechnology Information; UCSC, the University of California, Santa Cruz genome browser; SD, standard
deviation; MB, the Martin and Betensky estimator; IPW1 and IPW2, two inverse probability weighting estimators; HER2,
the protein the ERBB2 gene makes. Gene names (EGFR, ALK, KRAS and others) are gene symbols. This list also serves the
settings file.

## Decision log

> **2026-11-20: no clinical review.** These questions are now the study author's to decide, from the cited
> sources, as for the CRC study; the lack of clinical review is a stated limitation (design plan, question E,
> reversed). An ALK sensitivity analysis, SA12, is added to the plan; its panels are question 6's answer.
>
> **2026-11-23: questions 6 and 12 decided.** Question 6, option A (2026-11-22): a patient first sequenced on a
> panel that can't detect ALK fusions is unassignable. The eight capture panels detect them (the dry run's question
> 6 gives the evidence); UHN-48-V1, UHN-50-V2 and VICC-01-SOLIDTUMOR don't. Question 12 follows: no UHN patient
> remains, so SA11 is switched off and the center variable is DFCI, MSK and VICC. SA12 would repeat the primary
> analysis and is switched off too. Both are written into the settings.
>
> **2026-11-23: question 10 decided, PD-L1 out** (option A; the dry run's question 10 gives the reasons and the
> immunotherapy-era limitation). PD-L1 is named as later work.
>
> **2026-11-23: question 1 decided, nonsquamous primary** (option B; the dry run's question 1 gives the
> evidence). The histology rule keeps Adenocarcinoma, Carcinoma and Other histologies/mixed tumor, with blanks
> kept and stated. SA10 is switched off and SA7 stays. Squamous cell leaves the histology adjustment levels, and
> the all-histology view is not reported.
>
> **2026-11-23: question 2 decided, option C with the guideline's list** (the dry run's question 2 gives the
> evidence). A fifth group, Other recognized driver, holds ROS1 and RET fusions, BRAF V600E, MET exon 14
> skipping, ERBB2 exon 20 insertions and named ERBB2 missense hotspots. The reference is renamed No recognized
> driver, and NTRK fusions stay in it. SA4 is deleted.
>
> **2026-11-23: question 3 decided, option C, the dry run's provisional answer** (the dry run's question 3 gives
> the evidence).
> EGFR common stays as drafted. The guideline's other EGFR drivers join Other recognized driver: E709X,
> G719A, C, S and D, S768I, L858M, L861Q and L861R, exon 19 and exon 20 insertions, and T790M without a
> common variant. So does the exon 18 deletion-insertion E709_T710delinsD, which goes beyond the guideline's
> table. Question 13 is still open.
>
> **2026-11-24: question 4 decided, option A, the draft order** (the dry run's question 4 gives the
> evidence). A tumor with two listed drivers goes to the first listed group: EGFR common, ALK fusion, KRAS
> G12C, KRAS other, then Other recognized driver. No analysis leaves out tumors with two drivers (SA3 stays
> out). The screen is to count same-gene and cross-gene overlaps apart, and a cross-gene count of 11 or more
> means reviewing this question before the plan is locked.
>
> **2026-11-24: question 5 decided, option D, with the codons kept** (the dry run's question 5 gives the evidence). The two
> KRAS groups are one, KRAS mutant, since no survival difference was found between G12C and other KRAS tumors
> in this era; KRAS G12C is kept as a sensitivity analysis, SA13. Question 4's order now reads EGFR common,
> ALK fusion, KRAS mutant, then Other recognized driver. The KRAS codons stay 12, 13 and 61, and the RAS
> changes left in the reference are stated.
>
> **2026-11-24: questions 7, 9, 13 and 14 and the coverage setting decided** (the dry run's sections give the
> evidence). Question 7, option A: a 3-year horizon. Question 9, option A: the draft's labels, with the checks
> on other primaries skipped while no analysis reads them. Question 13, option B: Other recognized driver is
> described only, never compared; the floor stays 30, and a short EGFR common or reference group still stops
> the analysis. Question 14, option B: two descriptive lines beside Brown et al.'s figures, with the known
> differences (question 14 below). The coverage setting, option A: coverage is checked at gene level from the
> gene-panel files, as the CRC plan did.
>
> **2026-11-24: questions 8 and 11, item C1, the fusion rows and question 2's ERBB2 and MET scope decided** (the
> dry run's sections give the evidence). Question 8, option B': the CRC bars and labels, with a stated reading
> (question 8 below), a design difference from the CRC study. Question 11: smoking as never, former or
> current, histology in two levels, race described only, and imputation set in advance. Item C1: the screen
> counts, in four rows, the reference patients who received a drug aimed at a recognized driver. The fusion
> rows: a row naming a second gene counts, and a row describing a rearrangement inside the gene doesn't. The
> ERBB2 and MET scope: none of the optional changes. Every question in this document is now decided.
>
> **2026-11-24: item C2 and the choices never put as questions decided** (the dry run's C2 gives the evidence).
> The choices carried from the CRC plan are kept, except the last year band, now "2016 or later": the year of
> diagnosis is estimated, so a 2017 diagnosis can be coded 2018. The choices never put as questions are
> confirmed as drafted, with fuller sources; `study.cancer` names DFCI, MSK and VICC. Every choice is now
> decided except `study.registered_plan`, which waits on the registration.
>
> **2026-11-24: the checks before the lock decided** (the transcripts, the MET splice guard, the ROS1 and RET
> limitation and the citations; the dry run's C5 gives the evidence), as the dry run proposed. The transcripts are
> settled from GENIE's pipeline; the ROS1 and RET limitation is corrected; no rule changes; citations are marked as
> read in full or from the abstract, except Ellis et al. 2014, named through two open reprints of its table.
>
> **2026-11-24: `study.registered_plan` decided, the last choice.** It points to the provenance log
> (`docs/provenance/nsclc_bpc_v2.0.md` in the study's repository), where the registration's link goes, so the
> settings file is registered exactly as it is locked. Every choice in the settings is now decided.

## What the release holds (from its documentation)

From the GENIE BPC NSCLC v2.0-public Analytic Data Guide v5 (Synapse syn30557304) and the variable synopsis
(syn30557312), downloaded 2026-11-13:

- **Cohort:** NSCLC OncoTree diagnoses (adenocarcinoma, squamous cell, large cell, adenosquamous and
  others), stage I-IV at diagnosis, a sequencing report at DFCI, MSK or VICC between 2014 and 2017 or at
  UHN between 2014 and 2015, age 18 or older at sequencing, and at least two years of possible follow-up
  after sequencing; then randomly selected. Patients over 89 at any time are excluded.
- **Fields the study can use:** derived stage (`stage_dx`, with "Stage IV"), the broad histology category
  (`ca_hist_adeno_squamous`), cigarette use at diagnosis (`ca_lung_cigarette`: never, current, former in
  three kinds, unknown), the four centers, sequencing report times, regimens, and PD-L1 results on
  pathology reports (up to three per report, each with its own date: percentages, ranges or summary labels).
- **Not recorded:** MSI/MMR status (so the CRC study's S1, SA8 and SA9 don't carry over), and any lung
  location variable like CRC's tumor location.
- **Genomic files:** mutations, fusions and copy number, in cBioPortal format. The data guide notes that
  fusion files name their columns differently in the Synapse and cBioPortal versions.
- **Selection bias:** the data guide itself cites Brown et al., JAMA Oncol 2022;8:287-291, on bias from
  delayed study entry, the question this study asks.

## Questions

**1. The primary population: which histologies?**
Draft: every NSCLC histology at stage IV (only small cell and sarcoma categories are excluded, as a guard),
with sensitivity analyses restricted to nonsquamous (SA10) and to adenocarcinoma (SA7), and histology in
the adjusted model.
Alternatives: nonsquamous only, where broad molecular testing is routinely recommended (NCCN NSCLC
guidelines); or tumors with an adenocarcinoma component, which the CAP/IASLC/AMP guideline targets for
testing (Lindeman NI et al., J Thorac Oncol 2013;8:823-859, Recommendation 1.2). A narrower primary gives a
cleaner reference group but fewer patients; a sensitivity analysis can only narrow the primary, never widen it.
**Decided 2026-11-23: option B**, nonsquamous only (`cohort.rules`, rule `histology`). The settings cite the
CAP/IASLC/AMP guideline above, Recommendation 1.2; NCCN is no longer cited, since its version can't be named.

**2. Which drivers form groups?**
Draft: EGFR common (exon 19 deletion or L858R), ALK fusion, KRAS G12C, KRAS other, and the reference
"No listed driver".
Everything else stays in the reference: ROS1, RET and NTRK fusions, BRAF V600E, MET exon 14 skipping,
ERBB2, and uncommon EGFR variants. SA4 removes ROS1 and RET fusions from the reference.
Alternatives: more groups (each will likely be under 30 patients and so described only); or removing
every other targetable alteration from the reference, which the pipeline can do by sensitivity analyses
one result rule at a time.
**Decided 2026-11-23: option C (guideline list)** (`genotype.groups`, `genotype.reference`; SA4 deleted). The fifth
group, Other recognized driver, comes last, after the KRAS group (KRAS other then, KRAS mutant since question 5),
with the other genes the CAP/IASLC/AMP guideline calls for
(Lindeman NI et al., J Thorac Oncol 2018): ROS1 for advanced adenocarcinoma, and BRAF, RET, ERBB2 and MET in larger
panels; it lists NTRK only as an emerging marker. The reference is renamed No recognized driver; NTRK fusions, ERBB2
and MET amplification stay in it, stated.
**Decided 2026-11-24: the ERBB2 and MET scope and the fusion rows** (`genotype.groups`, now decided whole). None of
the optional scope changes is taken: ERBB2 keeps D769 and V842, MET stays exon 14 skipping, BRAF stays V600E,
and codons with except lists are kept. An ALK, ROS1 or RET fusion row counts when it names a second gene, in
any frame; a row describing a rearrangement inside the gene ("GENE-intragenic", "GENE-INTRAGENIC") doesn't,
and stays in the reference. After download the release's descriptions are listed, and any further drop is a
deviation recorded before any outcome is seen.

**3. The EGFR definition.**
Draft: in-frame deletions spanning any of codons 729-761 (exon 19, transcript NM_005228), or p.L858R.
Open: uncommon sensitizing variants (G719X, L861Q, S768I), exon 20 insertions, exon 19 insertions, and
a baseline T790M. In the draft these fall into the reference unless the tumor also has a common variant.
Since question 2, an uncommon EGFR variant could instead go to Other recognized driver.
The codon range and variant classes are to be checked against the release's calls.
**Decided 2026-11-23: option C, the dry run's provisional answer** (`genotype.groups`; `genotype.coverage.required` unchanged).
EGFR common stays as drafted. The other EGFR drivers on the CAP/IASLC/AMP guideline's list (Lindeman NI et al.,
J Thorac Oncol 2013;8:823-859, Table 12) go to Other recognized driver: E709X, G719A, C, S and D,
S768I, L858M, L861Q and L861R, exon 19 and exon 20 insertions, and T790M without a common variant; so does the exon 18
deletion-insertion E709_T710delinsD, which goes beyond the table. The EGFR changes the rules leave in the
reference are stated.

**4. Precedence when a tumor has two listed drivers.**
Draft: EGFR common, then ALK fusion, then KRAS G12C, then KRAS other. Co-occurrence is rare; the screen
counts it. Since question 2, Other recognized driver comes after KRAS other.
Since question 3, an EGFR common tumor often also carries one of Other recognized driver's EGFR calls (most
often T790M); it stays EGFR common, and the screen is to count these apart from other overlaps.
**Decided 2026-11-24: option A**, the draft order (`genotype.groups`), with no analysis leaving out tumors
with two drivers (SA3 stays out). Its limitations are stated: a tumor is labeled by its first-listed driver,
not the one that dominates it, and a KRAS change written as two records can be read as KRAS G12C. Since
question 5 there is one KRAS group, so the only such changes still read as a KRAS driver when they may not be
one are two calls in one codon that may together spell a stop codon: a G12C or G13C call beside a silent
call, or Q61R beside Q61*.

**5. KRAS other as a group of its own.**
Draft: yes, so non-G12C KRAS tumors don't sit in the reference. Alternative: fold them into the reference.
Since question 2, folding them into the reference is ruled out (KRAS is a recognized driver); the choice is
two KRAS groups or one, and which KRAS changes count.
**Decided 2026-11-24: option D, with the codons kept** (`genotype.groups`, `smallest_group.if_short`, SA13). One KRAS group,
KRAS mutant, with KRAS G12C as a sensitivity analysis; the codons stay 12, 13 and 61. Its limitations are
stated: KRAS changes at other codons, NRAS and HRAS changes and KRAS amplification stay in the reference, and
G12C-inhibitor use in trials after August 2018 can't be seen, since the release shows trial drugs only as
"Investigational Drug".

**6. Confirming "no driver" from the panel.**
Draft: a patient is assignable only if the first panel lists EGFR, KRAS and ALK. Because the panel files
list genes only, this is stated as a deviation. The open issue is ALK: a DNA panel detects ALK fusions only
if it tiles ALK's introns, which a gene list doesn't show. Question: which of the release's panels detect
ALK fusions, and should patients sequenced on the others be unassignable for ALK? The panel list is in the
genomic files, so it can be read only after download; GENIE's public panel information may answer it
before then.
**Decided 2026-11-22: option A**, with the panel list made final 2026-11-23 from GENIE 20.0-public's design file
and the labs' documents (`genotype.coverage.fusion_panels`). Since 2026-11-24 the gene-level check of EGFR's and
KRAS's codons is no longer stated as a deviation (the coverage setting, after question 14).

**7. The horizon for months alive (RMST).**
Draft: 3 years, as in the CRC study. Stage IV NSCLC without a driver often has shorter survival, while
the EGFR and ALK groups survive longer on targeted therapy (FLAURA, Soria JC et al., N Engl J Med
2018;378:113-125; ALEX, Peters S et al., N Engl J Med 2017;377:829-838). Alternative: 2 years.
**Decided 2026-11-24: option A**, 3 years (`time.horizon_years`). The settings cite the overall survival papers:
FLAURA (Ramalingam SS et al., N Engl J Med 2020;382:41-50) and ALEX (Mok T et al., Ann Oncol 2020;31(8):1056-1064).
With follow-up to August 31, 2020 (Kehl KL et al., JAMA Netw Open 2021;4:e2117547; the v2.0-public data guide states
no end date, so the date is approximate for this release), about 3% of patients, reported late in 2017, can't reach 36
months from diagnosis, each by 4 months or less; this is stated.

**8. What counts as material bias.**
Draft, carried from the CRC study: 2 months for RMST, 3 months for a median, a 10% change in a hazard
ratio, 2 months for a change in an RMST gap. With shorter survival in some groups, smaller bars may suit.
**Decided 2026-11-24: option B', the CRC bars with a stated reading** (`materiality.*`, `labels.*`, values unchanged).
The median bar stays 3 months, at or just below the smallest clinically meaningful gain for nonsquamous NSCLC (Ellis
LM et al., J Clin Oncol 2014;32:1277-1280, as reprinted in Cortinovis D et al., J Thorac Dis 2015;7:E541-E547, Table
1, and adapted in Fenchel K et al., Transl Lung Cancer Res 2016;5:115-119, Table 2; the paper itself could not be
read). The reading rule: for the HR-ratio and RMST-gap comparison rows only "clearly material" counts as material
bias; "material" is reported with its interval as "past the bar; chance not excluded"; a group's own overstatement is
read as in the CRC plan, section 11. This is a design difference from the CRC study, whose plan counted either label
as material bias. On made-up data with no true difference between groups, a comparison's RMST-gap change passed the
2-month bar 22-30% of the time with long delays and 8-11% with short ones, while "clearly material" arose about 2% of
the time (rough). The rule is in both labels' source, which the locked plan prints.

**9. What counts as another primary of this cancer.**
Draft: "Non Small Cell Lung Cancer" and "Lung Cancer, NOS". Open: whether "Small Cell Lung Cancer" in the
non-index file should also count. This list also decides which pathology reports a PD-L1 analysis reads.
**Decided 2026-11-24: option A**, the draft's labels (`source.genie_bpc.cancer_type_labels`). With PD-L1 out
(question 10) no analysis reads other primaries, so the labels change no patient, and the site-code and
near-spelling download checks are skipped, with the reason. The question reopens if an analysis that leaves
out other lung primaries is turned on.

**10. A biomarker analysis: PD-L1?**
Not in the draft. The natural counterpart of the CRC study's MSI/MMR analysis is PD-L1 on tumor cells, in
the usual categories: under 1%, 1-49%, and 50% or more (KEYNOTE-024, Reck M et al., N Engl J Med
2016;375:1823-1833; KEYNOTE-042, Mok TSK et al., Lancet 2019;393:1819-1830). Open questions:
- which results count: only those reported by the first sequencing report, as in the CRC study, or any;
- the antibody clones differ (the synopsis lists 22C3, 28-2, E1L3N, SP142, other and unknown); whether to
  restrict to one;
- testing was not yet routine early in 2014-2017, so Unknown may pass the 30% fallback.

Running it needs two additions to the pipeline: the adapter reading PD-L1 results, and settings that
group a percentage by cut points (today a biomarker's groups are lists of labels).
**Decided 2026-11-23: option A, PD-L1 left out** (no biomarker analysis in the settings). The reasons and the
immunotherapy-era limitation are in the analyses' source in the settings file; PD-L1 is named as later work.

**11. Adjustment variables.**
Draft: age (spline), sex, center (four centers, MSK the reference), cigarette use at diagnosis,
histology category, year of diagnosis (bands 2013 or earlier, 2014-2015, 2016-2017).
Open: how to group the six smoking levels (for example never, former, current, unknown); whether race
belongs in the model (the CRC study reported it descriptively).
**Decided 2026-11-24** (`adjustment.variables`, `missing_data.imputation_model`). Age (spline), sex, center
(DFCI, MSK and VICC; MSK the reference), smoking, histology and year bands. Smoking: never; former (quit over
a year ago, or time unknown); current (current, or quit under a year ago, since quitting just before a lung
cancer diagnosis is often because of symptoms); Unknown is missing. Histology in two levels: Adenocarcinoma
(the reference) and "Carcinoma or other". Race and ethnicity are described only, as in the CRC study;
residual confounding by Asian ancestry is stated. Brain metastases at diagnosis are left out. The imputation
model is set in advance (the CRC plan's section 9, on the pipeline's own engine), since a blank histology
likely takes the eligible patients lacking a variable past 5%. The year bands (item C2, decided 2026-11-24): 2013
or earlier, 2014-2015 and 2016 or later.

**12. Sensitivity analyses.**
Draft: S2 (treatment clock), S3 (delay, descriptive), SA1 (report within 6 months), SA2 (stratified by
center), SA4 (no ROS1 or RET fusions in the reference), SA5 (proportional hazards), SA6 (independence of
entry and survival, three estimators set in advance), SA7 (adenocarcinoma), SA10 (nonsquamous), SA11
(without UHN).
SA11 is there because UHN is the one center outside the United States: its sequencing window was shorter,
and its deaths can't come from the US National Death Index. Question: is death capture at UHN complete
enough for the primary analysis, or should UHN be left out of it?
**Settled by question 6 (2026-11-22):** UHN's only panels are hotspot panels, so no UHN patient is assignable,
and SA11 is switched off. SA10 is switched off by question 1 (2026-11-23): the primary population is
nonsquamous, so SA10 would repeat it. SA4 is deleted by question 2 (2026-11-23): ROS1 and RET fusions are in
Other recognized driver, so the reference holds none. SA13 (KRAS G12C only) is added by question 5 (2026-11-24).
The rest (S2, S3, SA1, SA2, SA5, SA6 with three estimators, SA7) were confirmed 2026-11-24, SA1's 6 months as item C2.
SA12 (the reference group only on panels that detect ALK fusions, added 2026-11-20) is switched off by question 6
(2026-11-23): every assignable patient's first panel already detects ALK fusions, so it would repeat the primary
analysis.

**13. When a group is too small.**
Draft: under 30 patients, a group is described, not compared. A short EGFR or reference group stops the
analysis for a decision (as RAS-mutant and wild type did in the CRC study); a short ALK or KRAS group is
described.
Since question 2, Other recognized driver needs one of two forms: compared when large enough (as the draft wrote it, in
`smallest_group.if_short`) or described only (`genotype.described_only`).
Since question 3 it also holds the uncommon EGFR drivers. Its EGFR exon 20 insertions, like its ERBB2
mutations, had no approved drug during follow-up.
**Decided 2026-11-24: option B** (`genotype.described_only`, `smallest_group.if_short`, `smallest_group.patients`).
Other recognized driver is described only, never compared, whatever its size. The floor stays 30; a short EGFR
common or reference group still stops the analysis, and a short ALK fusion or KRAS mutant group is described.
In S2, SA1, SA7 and SA13 the group's own bias estimates keep their labels, as a short group's do in the CRC
plan's secondary analyses; this is stated.

**14. A positive control.**
The CRC study compared its overall naive-minus-corrected median with Brown et al.'s published figure.
Brown et al. 2022 also covers NSCLC; its NSCLC estimate is to be taken from the paper and recorded as this
study's positive control.
**Decided 2026-11-24: option B**, two lines, both descriptive. No settings choice holds a positive control, so it
is recorded here, in the questions document registered with the settings, as the CRC plan carried its own
(section 6). The figures were taken from the paper before any NSCLC data were seen (Brown S et al., JAMA Oncol
2022;8:287-291, read in full):
- **Line 1:** the whole analysis cohort's naive-minus-corrected median overall survival from diagnosis, beside
  Brown et al.'s 12.0 months for stage IV NSCLC (N=727).
- **Line 2:** the EGFR common group's naive-minus-corrected median in S2 (survival from the start of first-line
  treatment, any regimen), beside Brown et al.'s 11.5 months (42.7 unadjusted minus 31.2 adjusted, the two medians the
  paper gives; N=76) for EGFR-mutant stage IV NSCLC from the start of first-line erlotinib or gefitinib.

A gap from either figure is not a failed check, and no definition is changed to move it. Known differences
from Brown et al.:
- **Release:** ours is v2.0-public; theirs is most likely NSCLC v2.1-consortium, an inference: their paper doesn't
  name it, and a commit of August 2, 2021 in their code repository, which changed only the CRC data file, is titled
  "Updated data to correspond to NSCLC v2.1 consortium".
- **Centers:** ours are DFCI, MSK and VICC (no UHN patient is assignable, question 6); whether theirs included
  UHN is not stated, and no NSCLC code was published.
- **Sequencing years:** the release's data guide gives 2014-2017 for DFCI, MSK and VICC; Brown et al. say
  2015-2017, as do the methods of Choudhury NJ et al., Clin Cancer Res 2023;29:3418-3428, for the same
  centers, so this may not be a real difference.
- **Histology:** ours is nonsquamous, with blank histology kept (question 1); theirs is not stated, and no NSCLC
  code was published.
- **Panels:** we leave out patients first sequenced on a panel that can't detect ALK fusions (question 6);
  they didn't require a genotype.
- **Entry:** ours is the first sequencing report; their CRC code enters patients at `tt_cpt_report_mos`, which a code
  comment calls time to the date of genomic sequencing; the name suggests the report date. No NSCLC code was
  published.
- **EGFR definition and treatment (line 2):** theirs is EGFR-mutant on first-line erlotinib or gefitinib; ours
  is EGFR common (exon 19 deletions and L858R) on any first-line regimen. Osimertinib became the first-line
  standard only later.
- **Cohort size:** their 727 stage IV patients are fewer than the 797 de novo stage IV patients in v2.0-public
  (Choudhury 2023); the cause isn't published.

**The coverage setting, `genotype.coverage.when_only_genes_listed` (no numbered question).**
Draft: "deviation": the panel files list genes, not codons, so a panel counts as covering EGFR's and KRAS's
codons at gene level, stated as a deviation. The CRC study registered "accept_gene_level", since its plan said
in advance to check at gene level when the release has no coverage file.
**Decided 2026-11-24: option A, "accept_gene_level".** This plan checks coverage at gene level from the
gene-panel files, because the release has no coverage file, as the CRC plan did (section 4a). The eight
capture panels tile EGFR exons 18-21 and KRAS codons 12, 13 and 61 (GENIE 20.0-public
genomic_information.txt), so for them the gene-level check is a codon-level one. Who is assignable is the
same either way; the readiness report states the check as a note, not a deviation.

## What the pipeline needed before the NSCLC data could be screened (phase 3): built

- An NSCLC spec for the GENIE BPC adapter: **built from 2026-11-13** in
  `src/delayed_entry/adapters/genie_bpc/cohorts/nsclc_v2.0/`. It has the raw file list and column types
  (checked against the synopsis), the release list (folders, the 11 panels, the coded values) and the extra
  column `smoking_at_diagnosis`, and it is tested on made-up files shaped like the release. Each file's size
  and checksum is in `release_files.yml`, made with `scripts/synapse_release_list.py nsclc_v2.0` on
  2026-11-13: 56 files, the same IDs and versions as Synapse's public listing, 19 of them read by the study.
  The release's 11 panels include two UHN panels of about 50 genes, likely hotspot panels: relevant to
  question 6, whether ALK fusions can be detected. (Confirmed hotspot panels; question 6 decided 2026-11-22.)
- Reading the fusion file, so the ALK group and Other recognized driver's ROS1 and RET fusions can be
  assigned: **done 2026-11-15.**
- Settings the answers fill in, **added 2026-11-15** (empty in the draft; question 6 filled the
  first on 2026-11-23, question 13 the second on 2026-11-24 and item C1 the third on 2026-11-24):
  - `genotype.coverage.fusion_panels`, the panels that detect each gene's fusions (question 6);
  - `genotype.described_only`, groups described whatever their size (question 13);
  - `genotype.reference_drugs`, drugs by driver, for a count of the reference patients who received one
    (raised in the dry run, `docs/nsclc_review_dry_run.md`, item C1).
- PD-L1 reading and cut-point groups: not needed, since PD-L1 is out (question 10); named as later work.
- The capability profile's death capture for UHN (question 12): no longer needed, since no UHN patient is
  assignable (question 6, decided 2026-11-22).
