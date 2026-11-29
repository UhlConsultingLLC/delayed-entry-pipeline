> **2026-11-20: no clinical review.** These questions are now the study author's to decide, from the cited sources,
> as for the CRC study; the lack of clinical review is a stated limitation (design plan, question E, reversed). An
> ALK sensitivity analysis, SA12, is added to the plan; its panels are question 6's answer.

# NSCLC settings review: dry run

Status: **dry run done 2026-11-15; all fourteen questions, C1, the fusion rows and the coverage setting decided
since (2026-11-22 to 2026-11-24).** Each question keeps the provisional answer it was given, with its decision
dated beside it. The citations are checked (C4 and C5, 2026-11-24): every one was read in full or is cited only for
what its abstract states, except Ellis, named through two open reprints; what is left is optional by hand and
changes no registered figure (C4, "Not settled"). The pipeline work it called for (items 1-6 in C3) is built, and
so is the before-lock work found at Q2, Q3 and Q4 (C3, built 2026-11-24), except an optional EGFR-only check that
was not built. The last section shows the settings values the provisional answers would have written; the settings
file holds the decided values. A packet made from this dry run for a clinical reviewer (2026-11-16) was set aside
on 2026-11-20, when clinical review was dropped. The settings file and the questions document were then registered
on OSF, before any NSCLC clinical or genomic file was downloaded, and the settings were locked; the [provenance
log](provenance/nsclc_bpc_v2.0.md) gives the dates and the link.

**Decided by the study author:** Q6 (A, 2026-11-22), and Q12 with it; Q10 (A, 2026-11-23); Q1 (B, 2026-11-23); Q2
(C, guideline list, 2026-11-23); Q3 (C, as proposed, 2026-11-23); Q4 (A, as proposed, 2026-11-24); Q5 (D with K,
as proposed, 2026-11-24); Q9 (A), Q7 (A, 3 years), Q13 (B), Q14 (B) and the coverage setting (accept_gene_level),
all as proposed, 2026-11-24; Q8 (B'), Q11, C1 (four rows), the fusion rows (C) and Q2's ERBB2 and MET scope (none
of the optional changes), all as proposed, 2026-11-24; C2 and the choices never put as questions (as proposed,
2026-11-24); the two note fixes after the build (C6, 2026-11-24). A decided answer goes into
`settings/nsclc_bpc.yaml`, with `made_by` naming the study author wherever the whole choice is decided (C3). Every
decided answer but Q14's is there (written 2026-11-23 and 2026-11-24; C6's note fixes on 2026-11-25); Q14's goes
into the questions document instead. Only `study.registered_plan` was left, for the registration (C2, C3); decided
2026-11-24 (not a numbered question): the registration's link goes in the provenance log, not the settings, so
every choice is decided. The questions themselves are in [nsclc_settings_review.md](nsclc_settings_review.md).

For each item: the question in plain words, the draft's answer, the options, the evidence (with its source,
and whether it has been checked), the proposed answer, what depends on it, and the provisional answer once
discussed.

## Order of the dry run

**Part A: the three questions that decide pipeline work.** These come first.
- Q6 (ALK fusion detection by panel)
- Q12 (UHN)
- Q10 (PD-L1)

Q6 is taken before Q12 because its answer may settle Q12.

**Part B: the other clinical questions.**
- Population: Q1.
- The groups: Q2, then Q3, Q4 and Q5.
- Other primaries: Q9.
- Time and size of effect: Q7, then Q8.
- The model: Q11.
- Small groups: Q13.
- The positive control: Q14.

**Part C: other open items found while preparing.**
- C1, drivers found outside sequencing.
- C2, choices carried from the CRC plan.
- C3, process.
- C4, citations.
- C5 and C6 (added 2026-11-24): the checks before the lock, and two settings-note fixes after the build.

How the answers depend on each other:
- **Q6 → Q12:** if patients on panels that can't detect fusions are left out, UHN leaves the primary analysis, and SA11 has nothing left to test.
- **Q10 → Q9:** without a biomarker analysis, Q9 changes only a descriptive flag.
- **Q1 → SA7, SA10 and Q11:** the population decides which narrowing analyses make sense, and which histology levels the model has. Q1 is decided (B, 2026-11-23): SA10 is off, SA7 stays, Q11's histology had three levels (merged into two at Q11, 2026-11-24), and blank histology is a Q11 missing-data item.
- **Q2 → Q3, Q4, Q5, Q11, Q13 and C1:** Q2 is decided (C, 2026-11-23): a fifth group, "Other recognized
  driver", after KRAS other; the reference renamed "No recognized driver", with NTRK kept in it; SA4 deleted.
  What is left for each:
  - Q3: nothing left. Q3 = C puts the uncommon EGFR variants in the fifth group.
  - Q4: nothing left. Q4 = A (2026-11-24) keeps the draft order of the first four groups, with no overlap SA.
  - Q5: nothing left. Q5 = D with K (2026-11-24) joins the two KRAS groups and keeps KRAS G12C as SA13.
  - Q11: the genotype term gains a sixth level in passes 3a and 3b. (Updated 2026-11-24: Q5 = D joined the two KRAS groups, so the term has five levels in all; Q11 is decided.)
  - Q13: whether the fifth group is compared or only described; the settings won't load until one form
    names it. (Decided 2026-11-24, Q13 = B: the fifth group is described only, named in `genotype.described_only`, so nothing is left.)
  - C1: the drug list now concerns the fifth group's drivers too.
- **Q3 → Q13 and C1:** Q3 is decided (C, 2026-11-23). It adds roughly 22-36 patients to the fifth group (about
  0.22-0.26 times the EGFR common count in public data, mostly MSK's), so the fifth group is likely about 75-125
  patients. Afatinib in the reference now signals a missed EGFR driver, or a variant outside C's list (C1).
  C's exon 20 insertions had no approved drug for essentially all of follow-up, which bears on whether Q13
  compares the fifth group or only describes it.
- **Q3 → Q4:** under Q3 = C, EGFR common tumors often also carry one of Q3's EGFR calls (37 of 153 stage IV
  EGFR common patients in MSK's public data, mostly T790M). Precedence keeps them in EGFR common, and the
  screen is to report them apart from the other overlaps (C3).
- **Q3 → Q14:** Q3 = C keeps EGFR common as drafted, so Q14's EGFR line is unchanged.
- **Q4 → Q5 and Q14:** Q4 is decided (A, 2026-11-24): the draft order. Since Q5 = D (2026-11-24) the KRAS
  groups are one, so it reads EGFR common, ALK fusion, KRAS mutant, then Other recognized driver. Q14's lines
  are unaffected.
- **Q5 → Q4, Q7, Q8, Q11, Q13 and C1 (found 2026-11-24):**
  - Q5 = D (decided 2026-11-24) joins the two KRAS groups. Q4's sentences about sotorasib's indication and
    Q4's option D go, its public count of tumors matching two main groups falls from 9 to 3 of 3,625, and its
    two-record misreading shrinks to two calls in one codon that may spell a stop codon. Q4's order of the
    other groups and its trigger stay. Q11's genotype term and Q13's rule have one KRAS group.
  - Follow-up ended August 31, 2020 in the GENIE consortium's 2021 analysis of this cohort (Kehl 2021). Q7's
    3-year horizon and C1's drug dates depend on when follow-up ended; v2.0-public's own date is to confirm
    at download.
  - In a made-up simulation with no true difference between groups, a single comparison drew a "material"
    RMST-gap label about 21-30% of the time with delays longer than Brown et al.'s, and 9-13% with shorter
    ones. That bears on Q8's bars for every group.
- **Q14 → Q1:** the positive control is only a check if our population resembles Brown et al.'s. Q1 = B accepted a second known difference from Brown et al. (histology, besides Q6's panels), so Q14's whole-cohort line is descriptive only.

---

## Part A: questions that decide pipeline work

### Q6. Which panels can detect an ALK fusion?

**The question.** A patient counts in the reference ("No recognized driver" since Q2; the draft's "No listed
driver") only if the first panel could have found each main driver: EGFR, KRAS and ALK. EGFR and KRAS
drivers are small changes inside exons, but an ALK fusion is a break and rejoin whose breakpoint usually
falls in an intron. A panel's gene list says ALK is on the panel. It doesn't say whether the panel reads
ALK's introns.

**Draft.** A patient is assignable if the first panel lists EGFR, KRAS and ALK; because the gene lists show
only genes, the screen reports this as a deviation.

**Evidence (checked 2026-11-15).** The AACR Project GENIE 13.0-public data guide (December 25, 2022) describes
each center's assays. It is public; text read from the PDF. For the release's 11 panels:

| Panel(s) | Method (data guide) | Structural variants (fusions) |
|---|---|---|
| DFCI-ONCOPANEL-1, -2, -3 | Hybridization capture (OncoPanel) | Yes, called with BreaKmer; version 3 targets 191 intronic regions across 60 genes for rearrangement detection |
| MSK-IMPACT341, 410, 468 | Hybridization capture (MSK-IMPACT) | Yes, called with Delly |
| VICC-01-T5A, VICC-01-T7 | Foundation Medicine hybridization capture (T5a, T7 bait sets) | Yes: baits in targeted introns; fusions from clusters of chimeric read pairs |
| VICC-01-SOLIDTUMOR | Hotspot amplicon panel, 31 genes | No: point mutations and small indels only |
| UHN-48-V1 | Illumina TruSeq Amplicon Cancer Panel | No: SNVs and small indels only |
| UHN-50-V2 | Ion AmpliSeq Cancer (hotspot) panel | No: SNVs and small indels only |

Two consequences:
- **UHN:** its only panels in this release are the two hotspot panels, so no UHN patient's sequencing could
  have found an ALK fusion.
- **The guide's limit:** it says which panels detect fusions, but not, gene by gene, which introns each panel
  tiles.

Whether ALK's introns are among them, on the eight capture panels. Checked 2026-11-22 from the labs' own
papers, supplements and documents. Each panel's finding was cross-checked twice: once re-opening every source,
once looking for a different version or product. Sample counts are from Choudhury NJ et al., Clin Cancer Res
2023;29:3418-3428, Supplemental Table 1 (all 2,004 BPC NSCLC samples, not first tests only).

| Panel | Samples | ALK introns baited? | Basis |
|---|---|---|---|
| DFCI-ONCOPANEL-1 | fewer than 11 | Confirmed | Sholl LM et al., JCI Insight 2016, supplement: Table 1 lists ALK among the 30 genes with regions for structural rearrangements. Table 5 validates ALK detection in lung adenocarcinoma: 16 of 17 after review (the "94%"), 15 of 17 before. |
| DFCI-ONCOPANEL-2 | 430 | Confirmed, from the lab's group rather than its validation paper | Ramkissoon SH et al., Neuro-Oncology 2017;19(7):986-996, Supplementary Table 1, headed "Profile Oncopanel Assay v2" (309 unique genes/regions): ALK is among the genes whose introns are tiled. Two patents carry the same lab text (300 genes, 113 introns across 35 genes, ALK listed); Wong WJ et al., Genes Chromosomes Cancer 2016 gives the same counts. |
| DFCI-ONCOPANEL-3 | 298 | Confirmed (2026-11-23) | The lab's own sheet, "ONCOPANEL (POPv3) TEST INFORMATION" (PDF dated June 5, 2017, while v3 was in use; read from the Internet Archive copy because the original link is dead), lists ALK second among the 60 genes targeted for rearrangement detection. GENIE's design file lists ALK introns 18, 19 and 20 among DFCI's rearrangement regions (see "GENIE's design file" below). Kobayashi Y et al., Nat Commun 2022 reports OncoPanel calling EML4-ALK with an ALK breakpoint inside that intron-19 region, version not stated. |
| MSK-IMPACT341 | 14 | Confirmed | Cheng 2015: 33 introns across 13 genes, plus the TERT promoter; names EML4-ALK. |
| MSK-IMPACT410 | 473 | Confirmed | MSK's own target list: Hyman DM et al., Drug Discov Today 2015;20(12):1422-1428, Supplementary Table S2 (17 genes; file from MSK Pathology, March 2015) gives ALK intron 19, the whole intron. It is tied to 410 by the article (410 genes since February 2015) and its 410-gene Table S1. |
| MSK-IMPACT468 | 479 | Confirmed, weaker source | The lab's own slides (Ladanyi M, MSK-IMPACT symposium, November 2017): "Current content (468 genes)", 70 introns of 20 genes, ALK introns 17, 18 and 19. Benayed R et al., Clin Cancer Res 2019 (MSK) agrees that ALK introns 18 and 19 are tiled. FDA DEN170058 lists no introns and leaves rearrangements out of the authorized claim. |
| VICC-01-T5A | fewer than 11 | Confirmed (2026-11-23), intron 19 only | GENIE's design file has an explicit ALK intron-19 row for this panel, flagged as part of it. Duke's identical Foundation Medicine T5a file carries the same row. Earlier literature (Frampton's 2013 design; Ali SM et al. 2016) said the design baits ALK intron 19 but never named T5a. |
| VICC-01-T7 | 75 | Confirmed (2026-11-23), intron 19 only | Same as T5a: an explicit ALK intron-19 row, flagged as part of the panel, also present in Duke's identical T7 file. Foundation's 2016 sample report lists ALK first among its rearrangement (intron) genes. |

Limits, even where confirmed:
- Some designs bait ALK intron 19 only: MSK-IMPACT410 as of 2015, and Vanderbilt's Foundation panels (GENIE's
  design file). DFCI covers more: introns 19 and 20 and most of 18 on v1 and v2, introns 18 to 20 on v3. A
  fusion breaking in intron 18 or 20 can be missed on the intron-19-only panels.
- Tiled introns aren't detection of every fusion. OncoPanel v1 missed 1 to 2 of 17 known ALK-positive tumors.
  At MSK, RNA sequencing found EML4-ALK, KIF5B-ALK and CLTC-ALK fusions that DNA testing had missed on tiled
  introns (low DNA input, tumor purity or coverage; Benayed 2019).
- So the reference ("No recognized driver") still holds some missed ALK-positive tumors. That is a stated
  limitation; the data can't remove it.
- ROS1 and RET fusion detection is not part of the coverage rule, which stays EGFR, KRAS and ALK (Q2). Their
  detection limits are stated driver by driver (Q2).

**GENIE's design file (checked 2026-11-23).** Each main GENIE release has `genomic_information.txt`, the
regions every panel covers, as each center submitted them. It holds panel design only, no patient data. Both
files used here come from GENIE 20.0-public, the newest release: `genomic_information.txt` (Synapse
syn76452557) and `assay_information.txt` (syn76285059). They were downloaded with the study author's
sign-in, their checksums were checked, and they are kept outside the repository because GENIE's terms forbid
sharing them. Coverage of ALK's introns, on the hg19 human reference genome with ALK's standard exon
numbering (NM_004304), computed from each panel's rows:

| Panel | Intron 18 | Intron 19 | Intron 20 | Rows flagged as part of the panel? |
|---|---|---|---|---|
| DFCI-ONCOPANEL-1, -2 | 85% | 100% | 100% | Yes. GENIE labels these rows "exon" because each touches an exon. |
| DFCI-ONCOPANEL-3 | 100% | 100% | 100% | No (`includeInPanel` False); see below |
| MSK-IMPACT341, 410, 468 | none listed | none listed | none listed | MSK submitted exon rows only, for every gene |
| VICC-01-T5A, VICC-01-T7 | 1% | 100% | 3% | Yes |
| UHN-48-V1, UHN-50-V2, VICC-01-SOLIDTUMOR | 0% | 0% | 0% | Small hotspot panels |

What it settles:
- **Vanderbilt's T5a and T7 are confirmed.** Each has an explicit ALK intron-19 row, flagged as part of the
  panel.
- **DFCI v3 is confirmed.**
  - `includeInPanel` is the center's own flag. GENIE uses it for one thing only: building the gene list
    cBioPortal displays (Sage-Bionetworks/Genie, `genie_registry/bed.py`, `create_gene_panel`).
  - On DFCI v3, the flag is False on every row DFCI named by position instead of by gene: the genome-wide
    copy-number probes and the rearrangement regions.
  - Those rearrangement rows fall in exactly 60 genes, which matches the lab's sheet: 191 regions across 60
    genes.
  - Public DFCI data show variants and fusions reported from regions that only False rows cover.
  - Counting these rows departs from GENIE's general advice not to use False rows to define coverage. The
    write-up should say so and give these reasons.
- **MSK stays confirmed from MSK's own publications.** The file can't speak to it because MSK listed no
  introns. Hyman's intron-19 coordinates match the file's intron-19 interval exactly.
- **`assay_information.txt` agrees.** It lists structural variants for all eight capture panels and for none
  of the three hotspot panels. That is support only: the file's MSK platform fields are visibly wrong.

Limits of this check:
- GENIE keeps one region list for both DFCI v3 and v3.1. Version 3.1, from March 2018, added
  rearrangement probes. That v3 itself tiled introns 18 to 20 rests on the shared list; the 2017 sheet shows
  only that ALK was one of v3's rearrangement genes.
- Centers resubmit region lists, so the 20.0 lists may not be the ones in force when these samples were
  sequenced.
- The rows are the regions a center declares it targets, not measured bait coverage.
- When the data arrive, the after-download check (`check_download.py`, "D. Gene panels") lists any panel
  whose patients fail the genotype rule. A panel in the data but not on the list, such as
  DFCI-ONCOPANEL-3.1, would show up there.

**Result: all eight capture panels count as detecting ALK fusions.** They are DFCI-ONCOPANEL-1, -2 and -3,
MSK-IMPACT341, 410 and 468, VICC-01-T5A and VICC-01-T7. Vanderbilt keeps assignable patients, so the center
variable is DFCI, MSK and VICC.

**Options.**
- **A. Assignable only if the first panel detects all three drivers.** A patient sequenced first on a hotspot
  panel is unassignable, the same in every group. This is clean and symmetric. It removes every UHN patient
  and the VICC hotspot-panel patients from all groups.
- **B. The coverage rule applies to the reference only** (`applies_to: reference_only`, already supported).
  Hotspot-panel patients could still enter the EGFR or KRAS groups, but not the reference. This keeps more
  patients, but a center's patients would enter some groups and not others. That confounds the comparison
  with center and with that center's own entry delays.
- **C. Accept the gene list.** An ALK fusion a hotspot panel couldn't see leaves an ALK-positive patient in
  the reference. ALK-positive patients often live for years on ALK inhibitors (ALEX), so the reference's
  survival is biased upward.

**Proposed answer: A,** with the list of fusion-detecting panels written into the settings with this table
as its source.

**Pipeline work it calls for.** The settings need a choice naming, for each fusion gene, the panels that
detect its fusions, and the coverage check reads that choice instead of the gene list. Small, but it's new.

**Depends on it.** Q12 and SA11. The center variable in Q11 loses UHN if no UHN patient remains.

**Provisional answer (2026-11-15): A.**
- A patient is assignable only if the first panel can detect EGFR and KRAS mutations and ALK fusions.
- Fusion detection comes from the GENIE data guide's assay descriptions, not the gene lists. So patients
  first sequenced on UHN-48-V1, UHN-50-V2 or VICC-01-SOLIDTUMOR are unassignable.
- Pipeline work: a setting listing the fusion-detecting panels, read by the coverage check.
- The study author's own check:
  - that DNA sequencing on the eight capture panels is trusted for ALK;
  - that leaving out the hotspot-panel patients is acceptable.

**Decided (2026-11-22) by the study author: A.** There is no clinical review (dropped 2026-11-20), so the
decision answers the two checks above.
- The fusion-detecting panels for ALK are the eight capture panels, made final on 2026-11-23 from GENIE's
  design file.
- Q12 follows: UHN has no assignable patients, so SA11 is dropped and the center variable is DFCI, MSK and
  VICC.
- SA12 now equals the primary analysis and is switched off for NSCLC.

### Q12. UHN: complete enough for the primary analysis?

**The question.** UHN (Toronto) is the one center outside the United States. Its deaths can't come from the
US National Death Index (`hybrid_death_source` lists Curated, EHR, NDI, Tumor Registry, Other), and its
sequencing window was 2014-2015, not 2014-2017.

**Evidence (checked 2026-11-15, NSCLC data guide).**
- Survival runs to death or the date last known alive, which comes from contacts with the center. A death
  that isn't captured therefore shows up as censoring at the last contact, not as extra survival.
- The data guide also says NAACCR (tumor registry) variables are not available for UHN patients. So UHN's
  race comes out missing, and its histology may come from pathology reports instead of the registry.

**Options.**
- **If Q6 is A:** the question answers itself. No UHN patient is assignable, so UHN is out of the primary;
  drop SA11 (it would repeat the primary) and UHN from the center variable.
- **If Q6 is B or C:** keep UHN in the primary, with SA11 as the check. Missed deaths become censoring, which
  biases only if patients leave UHN's care because they are dying. Or leave UHN out of the primary, making
  SA11 the primary.

**Proposed answer:** follows Q6. If A, UHN out, SA11 dropped.

**Provisional answer (2026-11-15): follows from Q6 = A.**
- No UHN patient is assignable, so UHN is out of every analysis.
- Drop SA11. Remove UHN from the center variable's levels (DFCI, MSK, VICC; MSK the reference).
- Every remaining center is in the United States, so every death can come from the National Death Index.
- What the plan states: UHN leaves because its panels couldn't detect ALK fusions, not because of
  its death data. The death-data question is moot.

### Q10. PD-L1: in or out?

**The question.** The CRC study had a biomarker analysis besides the genotype groups (MSI/MMR). The NSCLC
counterpart would be PD-L1 on tumor cells (under 1%, 1-49%, 50% or more).

**Evidence (NSCLC data guide pp. 89-95, checked 2026-11-15, corrected 2026-11-23).**
- Each pathology report holds up to three PD-L1 tests, each with its own date (`pdl1_prepaint`, days from
  birth). Entry (`dob_cpt_report_days`, p. 112) is counted from the same birth date, so a test's timing
  against entry is a subtraction.
- Each test has four result-format flags:
  - a percentage or range of tumor cells (the only format that gives the under 1%, 1-49%, 50% or more
    groups);
  - a percentage or range of immune cells;
  - a combined positive score, which counts both;
  - a summary (High, Low, Positive, Negative, Indeterminate).
- The antibody is recorded as 22C3, 28-2, E1L3N, SP142, other or unknown. The release prints "28-2"; the
  real clone is 28-8, but code must match the release's spelling.
- The ready-made `pdl1_positive_any` counts anything above 0% on tumor or immune cells. It can't give the
  cut points.
- The guide gives no counts and says nothing about how complete PD-L1 results are.

**Timing (US approvals, checked against FDA records 2026-11-23).** PD-L1 decided treatment only for
pembrolizumab given alone.
- **Second line, no test needed:**
  - nivolumab, March 4, 2015 (squamous) and October 9, 2015 (nonsquamous);
  - atezolizumab, October 18, 2016.
- **Second line, test needed:** pembrolizumab, October 2, 2015, for tumor proportion score (TPS, the share of
  tumor cells that stain) of 50% or more, with the 22C3 companion test. Widened to 1% or more on
  October 24, 2016.
- **First line, test needed:** pembrolizumab alone.
  - 50% or more from October 24, 2016 (KEYNOTE-024; Reck M et al., N Engl J Med 2016;375:1823-1833).
  - 1% or more from April 11, 2019 (KEYNOTE-042; Mok TSK et al., Lancet 2019;393:1819-1830).
  - Both labels exclude EGFR- and ALK-positive tumors.
- **First line, no test needed:** pembrolizumab with chemotherapy.
  - Nonsquamous from May 10, 2017 (full approval August 20, 2018).
  - Squamous from October 30, 2018.
- In the BPC NSCLC cohort paper, 175 of 289 patients given a checkpoint inhibitor in second line or later
  got nivolumab (Choudhury NJ et al., Clin Cancer Res 2023). Most immunotherapy in this window wasn't chosen
  by PD-L1.

**How complete PD-L1 would be (checked 2026-11-23).** The pipeline counts only results dated on or before
the entry report (`timing: by_entry_test`, as in the CRC study's S1).
- **Before the first approval:** US testing was close to zero, 3% of treated patients in the second quarter
  of 2015 (an FDA analysis of Flatiron Health data).
- **After it:** among newly diagnosed metastatic NSCLC, the share ever tested was 18% in late 2015, 62% in
  late 2016 and 71-76% in 2017 (Velcheti V et al., PLoS One 2018, Table 3). That counts a test at any time,
  more generous than by entry.
- **In BPC NSCLC itself:** 55% of patients treated with a checkpoint inhibitor had no PD-L1 status (Liu et
  al., BMC Pulm Med 2024). Those are the patients most likely to have been tested.
- **Estimate:** Unknown is likely 45-70%, well above the 30% limit (`biomarker.unknown_max_share`). The
  analysis would fall back to description only, as the CRC study's S1 did.
- **Missingness would differ by group:** the first-line label excluded EGFR and ALK tumors, so those groups
  had the least reason to be tested.

**Pipeline work (checked 2026-11-23).** The adapter reads no PD-L1 today; NSCLC's `pathology_results` is
empty.
- **New pieces, needed for any PD-L1 option, even a description:**
  - a reader for 3 slots by 4 formats, including ranges and "<1";
  - a settings form that groups a percentage by cut points;
  - matching code, labels, download checks;
  - tests.
- **Size:** about 9-11 files, 300-450 lines and 40-60 tests.
- **Reused unchanged:** everything after the results table (the biomarker analysis, the 30% fallback, the
  smallest-group rule, privacy masking, the R passes).
- **Comparison:** it is the largest remaining piece of work. Every other open question now needs settings
  only.

**Considerations.**
- **Test timing is the problem specific to PD-L1.** Doctors ordered the test when immunotherapy was on the
  table, mostly after entry. Counting only tests by entry leaves most patients Unknown. Counting later tests
  ties a patient's group to living long enough to be tested, which adds a delayed-entry bias of its own.
- **Leaving PD-L1 out doesn't distort the driver comparison.** PD-L1 doesn't cause a tumor's genotype.
  Adjusting for it would remove part of the genotype difference instead.
- **Treatment changing during follow-up isn't a PD-L1 reason.** It applies to the driver groups too
  (osimertinib for EGFR T790M, November 13, 2015).
- **It answers a different question.** In this window, survival by PD-L1 would mostly reflect who received
  pembrolizumab.

**Risk to state if PD-L1 stays out.**
- **The immunotherapy era.** Immunotherapy reached patients without drivers (and KRAS tumors) far more than
  EGFR or ALK tumors. So the reference group's survival likely rose during 2015-2019 more than some driver
  groups'.
  - **The dates that apply (added 2026-11-23, after Q1 = B):** the population is nonsquamous, so they are
    second-line nivolumab from October 9, 2015, and first-line pembrolizumab with chemotherapy from May 10,
    2017, inside follow-up. The squamous dates (March 4, 2015 and October 30, 2018) no longer apply.
  - **After Q2 = C (added 2026-11-23):** the reference now holds only tumors without a recognized driver,
    the patients immunotherapy reached most, so the era limitation bears slightly more on the reference.
- **The primary passes don't follow it.** The naive and corrected passes have no calendar-year term; year
  bands enter only the adjusted and weighted models.
- **It bends one assumption.** In a fixed sequencing window, an earlier diagnosis means a longer wait to
  sequencing. Once survival improves with calendar time, that makes entry time and survival slightly
  dependent (the quasi-independence check, SA6).
- **Likely small.** A toy simulation on made-up values put it at well under a month of median survival,
  below the materiality bars. It is still a stated limitation.
  - The toy modeled one reference group with no histology mix: a 10-month median, with gains from October
    2015 and mid-2017, near the nonsquamous dates. It was not re-run for the nonsquamous population after
    Q1 = B (for example with Ellis et al.'s nonsquamous baseline of about 13 months; see Q8).

**Options.**
- **A. Out.** Recorded with the reasons above and named as later work. The plan states the
  immunotherapy-era limitation. No pipeline work.
- **B. Describe only.** A table of PD-L1 by driver group and year. It needs the whole PD-L1 reader anyway,
  and the pipeline's description-only path still reports survival by PD-L1 group. A table with no survival
  would need a new analysis kind.
- **C. Full analysis.** Almost certainly falls back to B on its own, since Unknown will pass 30%.

**Depends on it.** Q9. Turning on any PD-L1 analysis would switch Q9's site-code download check back on,
which could block the download. `biomarker.unknown_max_share` stays in the settings but unused if PD-L1 is
out.

**Proposed answer: A, out.**

**Provisional answer (2026-11-15, reasons revised 2026-11-23): out.** The plan records why:
- most patients would be Unknown, since testing began during the sequencing window, and the analysis would
  fall back to description;
- the test's timing ties a PD-L1 group to treatment decisions and to survival after entry;
- it would take the largest remaining pipeline work for what would most likely be a description only.

**Decided (2026-11-23) by the study author: A, out.**
- There is no PD-L1 analysis and no pipeline work. PD-L1 is named as later work.
- `biomarker.unknown_max_share` stays in the settings, unused.
- The plan states the immunotherapy-era limitation above, with the nonsquamous dates (Q1 = B).
- Q9's site-code download check stays off.

---

## Part B: the other clinical questions

Evidence for these is checked as each one is reached.

### Q1. The primary population: which histologies?
- **Draft:** every NSCLC histology at stage IV; SA10 nonsquamous, SA7 adenocarcinoma.
- **Options:** keep all histologies, or make nonsquamous the primary.
- **Trade-off:**
  - All histologies: a sensitivity analysis can only narrow the primary, so this keeps both narrower views.
  - Nonsquamous: the population where driver testing is recommended. The reference would then not be full of
    squamous tumors, which almost never carry these drivers.
- **Evidence (checked 2026-11-15; corrected and extended 2026-11-23):**
  - **The release's histology field.** `ca_hist_adeno_squamous` has six values: Adenocarcinoma, Carcinoma,
    Squamous cell, Sarcoma, Small cell carcinoma, Other histologies/mixed tumor.
    - Every string in the settings matches exactly once trimmed. The synopsis writes "Squamous cell " with a
      trailing space; the pipeline trims.
    - The documents don't say which tumor codes go in "Carcinoma" or "Other histologies/mixed tumor"
      (adenosquamous presumably goes in the latter).
    - Histology can be blank: about 12% of the CRC cohort was. Blanks pass the primary rule and are dropped by
      SA7 (SA10 is off). So SA7 is the only view without blank-histology patients, who may include squamous
      tumors. SA7 is also what makes the reports describe histology with its Missing count, and the readiness
      screen's Missing values table shows the blank count, over all patients, before the plan is locked.
  - **How common squamous tumors are.** About 9-10% of BPC NSCLC: 171 of 1,846 (Choudhury NJ et al., Clin
    Cancer Res 2023, Table 1). No stage IV figure is published. That is about half the share in registries,
    a sign that squamous patients were sequenced selectively.
  - **Drivers in squamous vs adenocarcinoma** (DFCI OncoPanel data in GENIE, Adib et al. 2022):
    - EGFR 0.9% vs 17.9% (Adib counts L858R, exon 19 deletions and exon 20 insertions, so slightly more than
      EGFR common);
    - ALK 0.9% vs 2.5%;
    - KRAS G12C 2.1% vs 15.3%;
    - other KRAS about 2-4% vs 12-22%.
    - So about 9 in 10 squamous tumors land in the reference. Squamous would be roughly 13-20% of the
      reference and 1-3% of each driver group.
  - **Testing guidance in 2014-2017.** The CAP/IASLC/AMP guideline (Lindeman 2013) didn't recommend routine
    testing of squamous tumors, only selective testing (never-smokers, small biopsies, mixed histology).
    - The "adenocarcinoma component" wording is Lindeman NI et al. 2013 (J Thorac Oncol 8:823-859),
      Recommendation 1.2. The settings' cohort-rule source now cites 2013 (Q1 = B); 2018 stays as the source
      for the groups (C4).
    - The 2018 update's line on other histologies is Statement 11, an expert opinion with no examples;
      "young age, no smoking" comes from 2013 Recommendation 1.3.
  - **Brown et al.** (JAMA Oncol 2022) state no histology restriction and give no breakdown. "Their
    population was all histologies" is an inference, not something the paper says.
    - Their EGFR line is effectively nonsquamous either way, so Q14's EGFR comparison is unaffected.
    - Since Q6 = A removed hotspot-panel patients, the whole-cohort line is no longer like-for-like with
      Brown anyway.
  - **Other BPC NSCLC papers** (Choudhury 2023; Liu 2024) used all histologies.
- **Correction:** the draft said eligibility rules, not testing policy, decided who is in the cohort. That
  is wrong. BPC samples from patients already sequenced, so clinicians' selective sequencing of squamous
  tumors decided which squamous patients are in.
- **What squamous tumors in the reference do to this design:**
  - **Every comparison moves together.** Each comparison's change from naive to corrected is the driver
    group's own gap minus the reference's. Whatever the squamous tumors do to the reference moves every
    comparison by the same amount.
  - **A mixed reference can bias its own corrected curve.** If squamous tumors were sequenced later (an
    indirect sign: Lung-MAP, a squamous-only program, sequenced after first-line progression), the mix breaks
    the assumption that delay and survival are unrelated, even if it holds within each histology.
  - **SA6 would not catch it.** In a toy on made-up values, SA6's check stayed near zero while the corrected
    reference was off by 0.2-0.7 months.
  - **The adjusted model (pass 3a) is barely affected;** its group comparisons rest almost entirely on
    nonsquamous patients.
  - **Weighting (pass 3b) can't balance it.** It can't give EGFR or ALK patients the cohort's squamous share,
    so those rows will likely be labeled imperfectly balanced.
  - **SA10, the clean view, gets only the unadjusted passes:** no adjusted model, weighting, proportional
    hazards check or quasi-independence check.
- **Cost of a nonsquamous primary:**
  - It drops roughly 50-90 patients, nearly all from the reference. Intervals widen about 7-12% for the
    reference's own estimates and about 2% for the driver comparisons.
  - It loses the all-histology view, since a sensitivity analysis can only narrow.
- **Found on the way (settle either way):**
  - **Blank histology and missing data.** The settings set no `missing_data.imputation_model`, and the
    complete-case limit is 5%. If histology is blank as often as in CRC, the screen will block and the run
    will stop after the plan is locked. Settle at Q11, before locking. (Settled at Q11, 2026-11-24: `missing_data.imputation_model` is now in the settings, and the same day the pipeline's category draws gained a guard against sparse cells.)
  - **Unchecked label strings.** The download check verifies labels only for cohort rules written as
    "in [...]". A typo in a "not_in" rule, a subset condition or an adjustment level would pass unnoticed. A
    nonsquamous rule should be written as "in [Adenocarcinoma, Carcinoma, Other histologies/mixed tumor]"
    so it is checked. **Resolved for histology by the decision (2026-11-23):** the rule is written that way,
    so the download check covers all three labels (C3). The center and sex adjustment levels are still
    unchecked.
- **Options:**
  - **A. All histologies (the draft).** Keep SA10 (nonsquamous) and SA7 (adenocarcinoma). Add histology to
    S3's delay table: settings only, no outcomes read, and it shows whether squamous tumors were sequenced
    later. The plan states the reference-mix limitation.
  - **B. Nonsquamous primary.** The cohort rule becomes histology in [Adenocarcinoma, Carcinoma, Other
    histologies/mixed tumor], with blanks kept and stated. SA10 is switched off and SA7 stays. Every pass
    runs on this population. The plan states that the all-histology view is not reported and why.
- **Proposed answer (revised 2026-11-23): B, nonsquamous primary.**
  - The primary passes are unadjusted, and a squamous-heavy reference shifts every comparison in a way SA6
    can't detect.
  - It is the population that was routinely tested.
  - The all-histology view's main reason, Brown comparability, was weakened by Q6.
  - The case for A is real: BPC NSCLC papers use all histologies, and A keeps all three views.
- **Provisional answer (2026-11-15), superseded by the 2026-11-23 evidence:** keep the draft (all NSCLC
  histologies at stage IV). Since clinical review was dropped, its open point is the study author's own
  check, answered here.
- **Decided (2026-11-23) by the study author: B, nonsquamous primary.**
  - The cohort's histology rule becomes histology in [Adenocarcinoma, Carcinoma, Other histologies/mixed
    tumor], with blanks kept and stated.
  - SA10 is switched off, since it would repeat the primary. SA7 (adenocarcinoma only) stays.
  - "Squamous cell" leaves the histology adjustment levels.
  - The plan states that the all-histology view is not reported, and why.

### Q2. Which drivers form groups, and what stays in the reference?
- **Draft:** EGFR common, ALK fusion, KRAS G12C, KRAS other; everything else in the reference. SA4 removes
  ROS1 and RET fusions from the reference.
- **Open:** whether to clear the reference of every recognized driver, by analogy with the CRC study's SA4:
  - ROS1, RET and NTRK fusions;
  - BRAF V600E;
  - MET exon 14 skipping;
  - ERBB2;
  - uncommon EGFR variants.
- **Pipeline note:** SA4's rule names one kind of result (fusion or mutation), so mixing fusions and
  mutations needs either several sensitivity analyses or a small pipeline change (a list of rules).
- **Evidence (checked 2026-11-15; corrected and extended 2026-11-23):**
  - **Targeted drugs during follow-up** (FDA dates checked against Drugs@FDA):
    - ROS1: crizotinib, March 11, 2016 (off-label use was guideline-supported from late 2014); entrectinib,
      August 15, 2019.
    - BRAF V600E: dabrafenib with trametinib, June 22, 2017 (confirmed); vemurafenib or dabrafenib were used
      off-label or on trials before.
    - MET exon 14 skipping: off-label crizotinib from about 2017; capmatinib, May 6, 2020; tepotinib,
      February 3, 2021.
    - RET fusions: off-label cabozantinib or vandetanib, modest; selpercatinib, May 8, 2020; pralsetinib,
      September 4, 2020.
    - NTRK fusions: larotrectinib, November 26, 2018; entrectinib, August 15, 2019.
    - ERBB2 (HER2) mutations: no approved drug until August 11, 2022.
    - Only ROS1 and BRAF V600E had an approved drug inside the 2014-2017 sequencing window.
  - **The release's drug list** (data guide Appendix 2, pp. 118-121) names many of these drugs. That only
    shows someone in the release got them for some cancer: regimens were curated for every cancer a patient
    had (p. 66). Trial drugs mostly appear as "Investigational Drug", though a few trial-only drugs appear by
    name.
  - **How common** (stage IV nonsquamous, estimated from MSK 2014-2017, Benayed R et al., Clin Cancer Res
    2019; DFCI, Adib 2022; and others):
    - MET exon 14 about 3.5%;
    - BRAF V600E about 1.9%;
    - ROS1 about 1.6%;
    - RET about 1.5%;
    - NTRK 0.1-0.3%;
    - ERBB2 mutations about 2-3%;
    - uncommon EGFR about 4-6%: about a third are exon 20 insertions, the rest mostly G719X, L861Q, S768I
      and E709 changes (Q3).
    - Together: roughly a third of the draft's reference (public MSK stage IV data: about 36%), at least as
      much as the squamous share Q1 removed.
  - **Their survival is mixed.** ROS1, BRAF V600E and treated MET exon 14 do well; untreated MET exon 14,
    ERBB2 and EGFR exon 20 insertions do about as well as driver-negative patients or worse.
  - **The other BPC NSCLC paper splits tumors the way C does.** Choudhury NJ et al., Clin Cancer Res 2023
    has three parts: 44% targetable, 18% KRAS other than G12C, 38% no druggable target.
  - **What the panels can detect** (GENIE 20.0 design file, plus MSK's own intron lists in Cheng 2015 Supp
    Table S1, Hyman 2015 Supp Table S2 and the 2017 MSK-IMPACT 468 slides):
    - **All eight capture panels:** BRAF V600, ERBB2 exon 20, EGFR exons 18-21 and MET exon 14's coding
      bases, plus RET's main breakpoint introns 10 and 11 (intron 7, a rare break, isn't on MSK-IMPACT341,
      MSK-IMPACT410 or VICC; corrected 2026-11-24, C5).
    - **ROS1:** introns 32-34 targeted on all eight; intron 31 targeted everywhere, but mostly unbaited at MSK because
      of repeated DNA (Benayed 2019) and about two-thirds listed on DFCI v1 and v2, which lack intron 35 (corrected
      2026-11-24, C5).
    - **NTRK:** patchy. NTRK1 is partial on most panels, NTRK2 is on about half, and no panel tiles NTRK3's
      own introns; ETV6-NTRK3 is reachable through ETV6 on most.
    - **DFCI v3:** its fusion introns are again its `includeInPanel` False rows, as for ALK (Q6). GENIE's design rows
      are the regions each center lists, not its baits, so repeats may be missed on any panel.
  - **The bigger limit is the kind of test, not the panel.** At MSK, RNA sequencing found a fusion or MET
    exon 14 change in about 15% of tumors that DNA sequencing had called driver-negative (Benayed 2019).
    FISH and IHC results aren't recorded (C1). So any reference here means "no driver found by the first
    panel's DNA sequencing".
  - **CRC precedent.** The CRC reference kept its other BRAF variants and removed them only in SA4, which changed
    nothing (the CRC study's results, not yet published). In NSCLC the other drivers are more common, and several
    had approved drugs.
  - **Under A, SA4 would test the smallest slice.** ROS1 and RET fusions are only about 5% of the
    reference, so a null SA4 would falsely reassure.
- **Pipeline facts:**
  - A group's rule may mix fusions and mutations (`any_of`), and groups take precedence in the order listed.
  - The coverage rule applies one requirement (EGFR, KRAS, ALK) to every patient, not one per group.
  - So an extra group needs no new pipeline code.
- **Options:**
  - **A. The draft.** Four groups; every other driver stays in the reference; SA4 removes ROS1 and RET
    fusions from it.
  - **B. The draft plus more sensitivity analyses.** Each would remove one kind of driver from the
    reference. The primary reference stays mixed.
  - **C. Add a fifth group, "Other recognized driver",** after the four listed ones and before the reference:
    - which drivers it holds is to decide, for example ROS1, RET and NTRK1-3 fusions, BRAF V600E and MET
      exon 14 skipping (and the uncommon EGFR variants, which join it under Q3 = C, decided 2026-11-23);
    - it is described if short, like ALK and KRAS;
    - the primary reference becomes "no recognized driver";
    - SA4 is then dropped, since the primary already does what it did.
- **The limit of C (revised 2026-11-23).** After Q6 = A, panel coverage barely binds: every capture panel covers BRAF
  V600, ERBB2 exon 20, EGFR exons 18-21, MET exon 14 and RET's main introns (10 and 11; intron 7, a rare break, isn't
  on MSK-IMPACT341, MSK-IMPACT410 or VICC), and every one targets ROS1's introns 32-34, while ROS1 intron 31 is mostly
  unbaited at MSK and about two-thirds listed on DFCI v1 and v2 (corrected 2026-11-24, C5). NTRK is poorly covered.
  Requiring coverage of these genes would still make patients unassignable in every group, so the coverage rule stays
  EGFR, KRAS and ALK. The plan states, driver by driver, that other drivers leave the reference only where the first
  panel detects them.
- **How C is written (checked 2026-11-23 on a test copy of the repository; settings only, no new
  code):**
  - A fifth group, "Other recognized driver", after KRAS other, with seven rules (the exact text is in the
    last section):
    - every fusion row naming ROS1 or RET;
    - BRAF p.V600E;
    - MET splice-site calls (Splice_Site) at codons 963-1010;
    - a MET guard rule naming p.X1010_splice (below);
    - MET missense changes at codon 1010, except D1010A, E, G and V;
    - ERBB2 in-frame insertions and duplications (In_Frame_Ins) at codons 770-831;
    - ERBB2 missense changes at 7 hotspot codons, with an except list (below).
  - The reference is renamed "No recognized driver".
  - SA4 is deleted, not just switched off: as written it stops the settings loading, and pointed at the new
    reference it would remove no one.
  - **The tests:** with the settings change alone, 6 fail: 4 in `tests/test_nsclc_spec.py` and
    `tests/test_settings.py`, and 2 in `tests/test_alk_sensitivity.py`. With the test edits (the new name,
    made-up BRAF V600E, MET, ERBB2 and RET calls, and new tests for the fifth group), 719 pass.
- **The MET exon 14 rules (check against the release before the lock; the transcript was settled 2026-11-24 from GENIE's pipeline and the CRC release, with a count by transcript after download, C5).** On NM_000245, exon 14 is
  c.2888-c.3028, codons 963-1010.
  - Splice-site calls anywhere in codons 963-1010 count.
  - The labels p.X963_splice and p.X1010_splice can also come from exon 13's donor site and exon 15's
    acceptor site, which don't skip exon 14. Both still count. This is rare, and the adapter reads only the
    protein change, so it can't tell them apart.
  - At codon 1010, only D1010N, H and Y count: they change exon 14's last base (c.3028). D1010A, G, V and
    E change exon 15's bases and are excepted.
  - **The p.X1010_splice guard** assigns no one new, since the range rule already counts that label. It
    makes the download check FAIL if no call is written p.X1010_splice, which catches a different MET
    numbering.
  - The rules count only Splice_Site calls. In the CRC release, intronic calls classed Splice_Region (labeled like
    p.X963_splice) or Intron (labeled like `p.*963*`) carry labels but are left out by their class.
  - If the release numbers MET on the longer transcript (NM_001127500), every label shifts by 18.
    Acceptor-side calls (p.X981_splice) still fall inside 963-1010 and count, but donor-side calls
    (p.X1028_splice) and D1028 changes are lost. The rule then matches some calls, not none, so only the
    guard notices. Whether to keep the guard or build a per-rule match check is open (C3). (Decided 2026-11-24, C5: both. The guard stays, the label check is now gene-aware, and a per-rule count was built.)
  - Under C a wrong MET rule spoils the primary analysis, not only a sensitivity analysis.
- **The ERBB2 rules.** On NM_004448, exon 20 is c.2308-c.2493, codons 770-831.
  - Settled 2026-11-24 (C5): GENIE's UniProt transcript list gives ERBB2 ENST00000269571 (NM_004448); in the
    CRC release ERBB2 rows carry ENST00000269571, with the RefSeq column blank.
  - In-frame insertions and duplications in exon 20 count.
  - Missense changes count at codons 310, 659, 660, 755, 769, 777 and 842. The except list, worked out
    from the reference codons, leaves S310F/Y, V659D/E, G660D, L755S/P/A, D769H/N/Y, V777L and V842I.
  - Codons plus except lists, not a list of variants: the download check FAILs for every listed variant
    absent from the release, while except lists are never checked. So a typo in an except list would
    silently count that variant.
- **Open (the study author's choice, added 2026-11-23): the ERBB2 and MET scope.** The rules above are the
  recommended scope, applied as the default. "ERBB2 mutations" is wider than exon 20 insertions alone, so
  the hotspot missense changes are in. Optional changes, one line each in the settings:
  - drop V842 (lab studies only; D769N, H and Y are on DESTINY-Lung01's eligible list);
  - add MET Y1003 (recommended out: it is not a skipping change);
  - add MET in-frame deletions (In_Frame_Del) at codons 963 and 1010 (recommended out);
  - count any BRAF V600 change (out: the label names V600E only);
  - an exact list of variants instead of codons plus except lists (each absent label then FAILs the
    download check).
  - Each choice rests on published papers and FDA labels only.
  - **Checked 2026-11-24 (public data, not GENIE, from secondary summaries rather than the data themselves):** each optional change moves about one patient
    or fewer in about 650-700. Each either departs from the FDA label that defines its driver (V600E; MET exon
    14 skipping; "activating HER2 mutations") or, for an exact list, turns the download check into many
    absent-label FAILs.
  - **Proposed answer (2026-11-24): none of the optional changes;** the recommended scope is marked decided.
  - **Decided (2026-11-24) by the study author: none of the optional changes.** Written
    2026-11-24; with the fusion rows, `genotype.groups` is decided.
- **Fusion rows.** Every fusion row naming one of these genes counts, whatever its partner or frame. It is
  the same open item as for ALK (end of the dry run). (Decided 2026-11-24, option C: a row naming a second gene counts, in any frame, and the intragenic rows are left out by their exact text.)
- **Side finding:** the download check says calls in a gene the sample's panel doesn't list are "not used",
  but the cohort does use them. Align the message or the code before the lock (done 2026-11-24: the message now says the cohort still uses them). It doesn't matter for this
  release.
- **The fifth group's size:** probably about 75-125 patients with Q3 = C's EGFR variants (about 55-90
  without them), not small. These are literature estimates, not BPC counts. Q13 decides whether it is
  compared or only described. The settings must name the group in exactly one of the two forms: both, or
  neither, is refused.
- **Which genes:** anchor the list to the guideline the settings already cite for the groups (Lindeman NI
  et al., J Thorac Oncol 2018), which names ROS1, BRAF, ERBB2, MET and RET.
  - That puts ERBB2 mutations in; ERBB2 amplification stays in the reference.
  - NTRK has no statement (it is listed only among emerging markers; C5): about 0.2% of NSCLC and poorly tiled. It
    stays in the reference, which is stated.
  - The uncommon EGFR variants join the fifth group too (Q3 = C, decided 2026-11-23).
- **Proposed answer (revised 2026-11-23): C, with the guideline's list.** The fifth group holds ROS1 and RET
  fusions, BRAF V600E, MET exon 14 skipping and ERBB2 mutations. NTRK stays in the reference. The reference
  becomes "No recognized driver", and SA4 is deleted.
  - Either way the plan states that the reference means "no driver found by the first panel's DNA
    sequencing".
  - Each comparison's bias is the group's own minus the reference's, so whatever the reference holds moves
    every comparison alike.
- **Provisional answer (2026-11-15): C,** with NTRK in and ERBB2 open; revised above.
- **Decided (2026-11-23) by the study author: C, with the guideline's list.**
  - A fifth group, "Other recognized driver", sits after KRAS other and before the reference. It holds ROS1
    and RET fusions, BRAF V600E, MET exon 14 skipping and ERBB2 mutations.
  - NTRK stays in the reference, which is stated.
  - The reference becomes "No recognized driver", and SA4 is deleted.
  - Q13 decides whether the fifth group is compared or only described. Q3 put the uncommon EGFR variants in
    it too (C, 2026-11-23).
  - The exact MET and ERBB2 rules are checked against the release before the lock. (Transcripts settled
    2026-11-24 from GENIE's pipeline and the CRC release; counts by rule and by transcript after download, C5.)
- **After Q1 = B (2026-11-23):** no answer changes. The reference is now nonsquamous, so the squamous share Q1
  described (about 13-20% of the reference) is gone.
- **After Q3 = C (2026-11-23):** no answer changes. The fifth group gains Q3's three EGFR rules, ten rules in
  all, and its likely size rises to about 75-125 patients.

### Q3. The EGFR definition
- **Draft:** in-frame deletions in codons 729-761 (exon 19, NM_005228), or p.L858R.
- **Open:** where the other EGFR drivers go. "X" means any amino-acid change at that codon (G719X: any change
  at codon 719). The drivers in question:
  - the uncommon point changes G719X, S768I, L861Q and L861R;
  - exon 20 insertions and exon 19 insertions;
  - E709X and exon 18 deletions;
  - de novo T790M (T790M without a common variant).
- **Evidence (rechecked 2026-11-23):**
  - **The exon boundaries are right.**
    - On NM_005228.5 and its twin ENST00000275493 in Ensembl (the European transcript database), on the GRCh37
      genome build: exon 18 is codons 688-728, exon 19 is 729-761 (99 bases), exon 20 is 762-823 and exon 21
      is 824-875.
    - Every boundary falls between two codons.
    - Sources: the NCBI RefSeq record (all four exons), and Reita D et al., Cancers (Basel) 2021;13:4926
      (exons 18-20; C4).
  - **The release should number EGFR one way** (checked on the CRC release; for NSCLC, its documentation is
    checked before the lock and its files after download, C3).
    - GENIE runs every center's calls through Genome Nexus, a shared annotation service, set in every version of its
      code since 2020 to Genome Nexus's UniProt transcript list (C5). That list pins EGFR to ENST00000275493
      (NM_005228.3); Genome Nexus's MSK list agrees for EGFR and MET, not for KRAS.
    - In the CRC release from the same program, all 55 EGFR rows are on that transcript, and every protein
      letter matches the reference sequence. No CRC call uses the old numbering that starts after the signal
      peptide (24 lower: L858R was once written L834R).
    - Annotation doesn't give every row a protein label (see "Odd spellings" below).
  - **The guideline's own EGFR list.** Lindeman NI et al., J Thorac Oncol 2013, Table 12, lists the EGFR
    mutations that each make up at least 1% of EGFR mutations:
    - E709 (K, A, G, V, D, Q), G719 (S, A, C, D), S768I, T790M, L858R, L858M (rare), L861Q and L861R;
    - exon 19 deletions, exon 19 insertions (at codons K739-I744) and exon 20 insertions (S768-V774).
    - Its footnote says all are generally sensitive to EGFR drugs except T790M and exon 20 insertions, and that
      E709 and S768 changes usually occur with another listed mutation.
    - The 2018 update doesn't reprint this table but reaffirms the 1% statement (statement 6.3, its methods
      supplement, Table 4b; C5).
  - **Drugs at entry and during follow-up** (Drugs@FDA and the labels):
    - **At entry (2014-2017):** only exon 19 deletions and L858R had a first-line EGFR drug label: erlotinib
      and afatinib throughout, and gefitinib from July 2015.
      - Osimertinib was labeled from November 13, 2015, for T790M after an earlier EGFR drug.
      - Erlotinib was labeled for any NSCLC after chemotherapy until October 2016.
    - **During follow-up:**
      - Afatinib's January 12, 2018 label widened first-line use to "non-resistant" mutations. The
        indication names no variant. Section 14.1 reports 32 patients with G719X, L861Q or S768I, 3 of whom
        also had L858R or an exon 19 deletion.
      - The label calls no variant resistant. T790M appears only in a mouse-model sentence (12.1), and exon
        20 insertions not at all.
      - Osimertinib went first-line on April 18, 2018, for exon 19 deletions and L858R only.
    - **Exon 20 insertions had no approved drug for essentially all of this cohort's follow-up.**
      - Amivantamab (May 21, 2021) and mobocertinib (September 15, 2021; withdrawn July 15, 2024) came at or
        after the end of curation, and neither is in the release's drug list.
      - No source gives the release's curation end date; it falls between about January 2020 and mid-2021.
        The consortium's 2021 analysis followed this cohort through August 31, 2020 (Kehl 2021, found at Q5,
        2026-11-24); whether v2.0-public keeps that date is to confirm.
      - Trial use would show only as "Investigational Drug".
    - **De novo T790M** had no first-line label at entry or during follow-up: osimertinib's T790M use required
      an earlier EGFR drug.
  - **Survival differs by kind.**
    - **G719X, L861Q and S768I** do worse than common EGFR on EGFR drugs.
      - With an EGFR drug first line, median overall survival was 24.0 vs 29.7 months (Chiu CH et al., J
        Thorac Oncol 2015).
      - On afatinib, Yang's group of point mutations or duplications in exons 18-21 (38 patients) had 19.4 months
        (Yang JC-H et al., Lancet Oncol 2015;16:830-838). On afatinib in LUX-Lung 3 and 6, exon 19 deletions had 31-33
        months and L858R about 20-28 (Yang JC-H et al., Lancet Oncol 2015;16:141-151). The 19.4 months is close to
        LUX-Lung 6's L858R median (19.6), a cross-trial comparison.
    - **Exon 20 insertions** live about as long as EGFR-negative patients, but shorter than common EGFR:
      - 24.3 months, vs 19.6 for EGFR-negative patients (p = 0.2) and 35.4 for common EGFR (p = 0.049)
        (Chouaid C et al., Target Oncol 2021);
      - on immunotherapy, no meaningful difference in overall survival from EGFR- and ALK-negative patients,
        though time to the next treatment was shorter (Girard N et al., Clin Lung Cancer 2022);
      - 16.2 vs 25.5 months against common EGFR (Bazhenova L et al., Lung Cancer 2021).
    - **No readable source** compared G719X, L861Q or S768I with driver-negative patients.
    - **De novo T790M:** in MSK's patients who had not had an EGFR drug, all 20 with T790M also had L858R
      or an exon 19 deletion (Yu HA et al., Ann Oncol 2014).
  - **How other studies grouped them:**
    - Singal G et al., JAMA 2019, which adjusted for delayed entry, treated pathogenic EGFR alterations as one
      group, with no variant list (so presumably exon 20 insertions too).
    - Jordan EJ et al., Cancer Discov 2017 (MSK, 2014-2016) put L861Q, G719A, E709_T710delinsD and the
      kinase-domain duplication with the common variants. It counted exon 19 insertions with the deletions (a
      precedent for B), and set exon 20 insertions apart.
    - Chouaid 2021 kept four EGFR groups (common, exon 20 insertions, other, negative), the closest to C.
    - Of the BPC NSCLC papers read (Choudhury 2023, Brown 2022, Hait 2025), none defines its EGFR group variant by
      variant in its text. Kehl 2024 (read in full, 2026-11-24) grouped EGFR mutations or structural variants as one;
      Lavery 2025 couldn't be read, nor Choudhury's figure 1B; its Supplemental Table 1 (samples by panel, Q6)
      gives no EGFR variant groups.
  - **How many patients move.** These are public data on cBioPortal (a public cancer-genomics data
    portal), mostly MSK's, not GENIE. Patient rows were read in memory and only counts kept.
    - **MSK's 647 stage IV lung adenocarcinomas** (Jordan 2017's study): 153 are EGFR common.
      - C as written below moves 37 (5.7%) out of the reference: 14 with an exon 20 insertion, 18 with G719X,
        L861Q, S768I, T790M alone or an exon 19 insertion, and 5 with E709X or E709_T710delinsD.
      - B moves 17.
    - **Across four public sets,** C as written moves about 0.22-0.26 patients per EGFR common patient (about
      0.2 without its two exon 18 rules). B moves about 0.11-0.14.
    - **For this cohort** (stage IV at diagnosis, roughly 600-650 patients), C moves roughly 22-36 patients
      if EGFR common is 100-140.
      - The rates come mostly from adenocarcinoma cohorts. Zehir's MSK set, which includes other nonsquamous
        types, gives a similar ratio. But about 31% of BPC's nonsquamous patients (all stages) are other or
        unknown histology, and these sets may share patients with BPC's MSK patients. So the real count is
        read at the screen.
      - Exon 20 insertions are about a third of those patients. The rest are mostly G719X, L861Q,
        S768I and E709 changes.
      - De novo T790M as the only such call: 1 of 860 and 0 of 2,298 public patients, so about 0-1 here.
      - Under C the fifth group is likely about 75-125 patients.
  - **How the pipeline matches.** This was tested on a test copy of the repository with made-up calls, through the
    pipeline's own matching. With the three rules below, the settings check passes, and the full suite gives
    the same totals as without them. No test covered these rules then; 71 tests for them were written
    with C (C3).
    - **A call counts if its codon span overlaps the rule's codons or ranges.** So an exon 20 insertion counts
      in each spelling seen in public data: a duplication (p.A767_V769dup), an insertion (p.D770_N771insSVD)
      or a deletion-insertion with a net gain (p.N771delinsGY, classed In_Frame_Ins). A list of variants
      would need every spelling. Nothing lists the release's own spellings yet (see the correction
      below); the per-rule match check (C3) would show whether each rule matches.
    - **Complex exon 19 changes split three ways by net length:**
      - a net loss (In_Frame_Del) goes to EGFR common;
      - an equal length (classed Missense_Mutation, for example p.E746_L747delinsIP) matches no rule;
      - a net gain (In_Frame_Ins) goes to the fifth group under C.
    - **Two calls in one tumor:**
      - L858R or an exon 19 deletion with T790M stays EGFR common.
      - T790M alone, or G719A with S768I, goes to the fifth group under C.
      - Under C, the screen's overlapping-groups note would also count every EGFR common tumor with one of C's
        calls. Most have T790M: 34 of MSK's 153 stage IV EGFR common patients (22%), and 37 (24%) have any C
        call. In that set the note rises from 3 to 40. MSK's first samples include about a third taken after
        some lung therapy, so BPC's share may be lower.
      - Precedence already puts these tumors in EGFR common, and the note says so, but it can't tell them
        from real two-driver tumors. So EGFR common with a C call is reported separately.
    - **An insertion at an exon boundary can't be placed from the protein label.**
      - p.D761_E762ins can be exon 19 or exon 20 DNA, p.K728_G729ins exon 18 or 19, and p.K823_G824ins exon
        20 or 21.
      - Under C, exon 19 and 20 insertions share the fifth group. So the only error is that a rare exon 18 or
        exon 21 insertion at a boundary is counted in it.
      - Under B, an exon 20 insertion written p.D761_E762ins would join EGFR sensitizing.
    - **Correction:** the screen doesn't list the release's labels. Only the download check reads labels, and
      only those named in variant lists.
- **Options:**
  - **A. The draft.** Every other EGFR driver stays in "No recognized driver".
    - Exon 20 insertions would shift the reference's survival little: they live about as long as EGFR-negative
      patients (Chouaid 2021), and on immunotherapy about as long as EGFR- and ALK-negative patients (Girard 2022).
    - No source compared G719X, L861Q or S768I with driver-negative patients, and those tumors could get EGFR
      drugs off label throughout, and on label from 2018.
    - The reference would hold tumors with a recognized driver, and EGFR exon 20 insertions would be handled
      unlike ERBB2's.
  - **B. Widen EGFR common into "EGFR sensitizing"**, adding G719X, L861Q, S768I and exon 19 insertions.
    - It moves about half as many patients as C, and leaves exon 20 insertions in the reference.
    - It mixes the trial population with patients whose survival is shorter and whose drug came later.
    - Because it comes first, it also takes a few tumors from the KRAS groups (1 of 2,298 public patients).
      Its exon 19 insertion rule would catch an exon 20 insertion written p.D761_E762ins.
    - Q14's EGFR line would change.
  - **C. Keep EGFR common as drafted, and put the guideline's other EGFR drivers in "Other recognized
    driver".** EGFR common stays the trial population (FLAURA's exon 19 deletions and L858R).
- **How C is written (as proposed, decided 2026-11-23):** three rules added to "Other recognized driver".
  - **EGFR missense changes** (Missense_Mutation) at codons 709, 719, 768, 790, 858 and 861, minus 19
    single-base changes. Of these, 18 are not on the guideline's list; the 19th is L858R, which is on it but
    goes to EGFR common first.
    - Excepted: G719R and V; S768C, G, N, R and T; T790A, K, P, R and S; L858P, Q, R and V; L861M, P and V.
    - Kept: E709K, A, G, V, D and Q; G719A, C, S and D; S768I; T790M; L858M; L861Q and R. That is Table 12's
      single-base list, without L858R.
    - Excepting L858R keeps a tumor out of the overlapping-groups note when L858R is its only call at these
      codons. An L858R tumor that also has T790M or another of C's calls is still counted.
    - The rule also keeps any other missense call at these codons that isn't a single-base change: two-base
      changes in one codon (for example p.T790L or p.G719F, neither on Table 12) and two-codon calls such as
      p.S768_V769delinsIL (S768I with V769L). In about 3,700 public patients, the only such call at codons
      719, 768, 790 or 861 was p.S768_V769delinsIL.
  - **EGFR in-frame insertions** (In_Frame_Ins) anywhere in exon 19 or 20 (codons 729-761 and 762-823). This
    is wider than Table 12's insertion positions (exon 19 K739-I744, exon 20 S768-V774).
  - **The exon 18 deletion-insertion E709_T710delinsD**, written as any EGFR in-frame deletion (In_Frame_Del)
    that touches codon 709 or 710. So it also takes p.E709_T710del and any longer exon 18 deletion that
    reaches either codon. This rule goes beyond Table 12, which lists only variants at 1% or more of EGFR
    mutations:
    - an E709-T710 deletion-insertion was found in 0.44% of EGFR-mutant patients (26 of 5,905; Huang Y et al., Lung
      Cancer 2022, abstract);
    - it transforms cells in the lab (Kobayashi Y et al., Clin Cancer Res 2015);
    - Jordan 2017 (MSK) counted it as sensitizing.
  - **Codons plus an except list, as for ERBB2.**
    - It keeps two-codon calls such as p.S768_V769delinsIL.
    - The download check doesn't FAIL over rare labels that may be absent (G719D, L861R).
    - The cost is the same as for ERBB2: a typo in an except list is never checked.
  - **De novo T790M stays in the fifth group.** It is on the guideline's list and moves about 0-1 patient.
  - **Coverage:** `genotype.coverage.required` keeps EGFR codons 729-761 and 858. The release's panel files
    list genes only, and every capture panel covers EGFR exons 18-21 (Q2), so adding C's codons would change
    no one. `genotype.coverage.required`'s note records this, in place of its "TO DECIDE: follows question 3".
- **What C still leaves in the reference** (stated in the plan):
  - EGFR point changes at codons the missense rule doesn't name, such as L747P (exon 19) or R776H (exon 20),
    and the 18 excepted single-base changes at its codons, such as G719R;
  - equal-length changes away from the missense rule's codons, such as p.E746_L747delinsIP and
    p.H773_V774delinsLM;
  - exon 18 in-frame deletions that don't touch codon 709 or 710, and exon 20 in-frame deletions;
  - exon 18 and exon 21 in-frame insertions away from the boundary codons;
  - the kinase-domain duplication and EGFR fusions. A fusion rule can only name the gene, so it would count
    every EGFR rearrangement row. EGFR fusion rows are to be counted by their fusion text at the screen (C3).
  - EGFR amplification, which isn't read. The guideline says copy number shouldn't be used to choose EGFR
    drugs (Lindeman 2013, recommendation 6.5).
  - Also, p.L858_A859delinsRS (L858R with A859S, written as one two-codon change) goes to the fifth group,
    not EGFR common. That gap is in EGFR common, under every option.
- **Optional changes, one line each** (the study author's; none taken, 2026-11-23):
  - leave out E709_T710delinsD (Table 12 only), or widen it to any exon 18 in-frame deletion (codons
    688-728);
  - leave out L858M (no L858M call in the public MSK sets whose codon-858 labels were listed), and with it
    codon 858 and its four except entries. p.L858_A859delinsRS then stays in the reference;
  - send de novo T790M to the reference (drop codon 790 and its five except entries);
  - an exact list of variants instead of codons plus except lists: each absent label then FAILs the download
    check, and two-codon calls are lost;
  - count L858R written as two codons (p.L858_A859delinsRS) in EGFR common, which changes the drafted EGFR
    common.
- **Before the lock: four general checks** (found by this check; pipeline work, added to C3; all four addressed 2026-11-24: the first three built as described, and the fourth by a gene-aware label check plus a per-rule count and a transcript check after download, not by the optional EGFR-only check (C3), so the bullets below describe the pipeline as found on 2026-11-23):
  - **Codon ranges:** the settings check accepts a reversed range such as [823, 762], which silently drops
    calls, and a three-number range, which crashes the screen. It should accept only [low, high].
  - **Trimming:** matching compares the gene and the variant class untrimmed, while the download check trims
    both.
  - **Odd spellings:** in the CRC release, 13 rows from VICC-01-T7 (an assignable panel) spell their class
    In_Frame_DEL or Frame_Shift_DEL and have blank labels, and some In_Frame_Del rows (fewer than 11) have labels with
    no codon number. None is in a driver gene there. An EGFR deletion written either way would miss every group, and
    no check notices. Add to the screen a count of nonstandard class spellings, and of blank or codon-less labels, in
    driver genes.
  - **The label guards ignore the gene.** p.L858R in any gene satisfies EGFR common's check. In the CRC release,
    p.G12C, one of the labels checked, occurs in NRAS (fewer than 11 rows) as well as KRAS, and a p.X1010_splice call
    in any gene would satisfy MET's guard. An EGFR-only guard needs new download-check code (a transcript and
    reference-letter check). The per-rule match check (C3) would cover the EGFR rules too.
- **Proposed answer: C, written as above.** It fits Q2 and keeps EGFR common the trial population. Its
  missense rule follows the guideline's own list. Its insertion rules cover whole exons 19 and 20, wider than
  Table 12's positions, and E709_T710delinsD goes beyond the table.
- **Provisional answer (2026-11-15): C**, with codons 719, 768, 790 and 861 and no except list. That rule
  would have counted every missense change at those codons. Revised above.
- **Decided (2026-11-23) by the study author: C, as proposed.**
  - EGFR common stays as drafted: in-frame deletions in codons 729-761 (exon 19), or p.L858R.
  - "Other recognized driver" gains the three EGFR rules written above: the missense rule with its 19 except
    entries, in-frame insertions anywhere in exons 19 and 20, and in-frame deletions touching codon 709 or 710.
  - None of the optional changes is taken, so de novo T790M and L858M join the fifth group.
  - Coverage is unchanged: `genotype.coverage.required` keeps EGFR codons 729-761 and 858 (every capture
    panel covers EGFR exons 18-21).
  - What C still leaves in the reference is stated in the plan.
  - Written into the settings 2026-11-23, with 71 tests for the three rules (C3).
  - Before the lock (C3): the four checks above; the separate count of EGFR common tumors that also carry
    one of C's calls; a count of EGFR fusion rows by their fusion text; and confirming, from the release's
    documentation, that it numbers EGFR on NM_005228. (All done 2026-11-24. The release's data guide names no transcript, so the EGFR numbering was settled from GENIE's annotation pipeline instead (C5); direct proof waits for the count by transcript after download.)

### Q4. Precedence when a tumor has two listed drivers
- **Draft:** EGFR common, then ALK, then KRAS G12C, then KRAS other.
- **Alternative:** leave double-driver tumors out.
- **After Q2 = C (decided 2026-11-23):** the fifth group's place is decided: "Other recognized driver"
  comes fifth, after the four main groups and before the reference. So Q4 now covers the order of the first
  four, and whether tumors with two drivers are left out (B) or tested in a sensitivity analysis (C).
  - A tumor with a main driver and a fifth-group driver goes to the main group. EGFR common with BRAF V600E
    stays EGFR common; KRAS other with MET exon 14 skipping stays KRAS other; ALK with ROS1 goes to ALK fusion.
  - A tumor with L858R and T790M stays EGFR common.
- **How the pipeline applies the order (checked 2026-11-24, in the code and on made-up tumors):**
  - The first group listed whose rules match a result on the first test wins. Later tests are never read.
  - The order of the four main groups can't change who is eligible, who is in the reference, or who is in
    the fifth group. It moves only a tumor that matches two of the four main groups, from one of them to
    another. So `reference_drugs` and Q14's whole-cohort line are unaffected by it, and Q14's EGFR line
    changes only if EGFR common stops being first.
  - Made-up tumors through the pipeline's own grouping code, with the current settings:
    - L858R with an EML4-ALK fusion: EGFR common.
    - Exon 19 deletion with KRAS G12C: EGFR common.
    - KRAS G12C with KRAS G13D: KRAS G12C.
    - ALK fusion with KRAS G12D: ALK fusion.
    - ALK fusion with a ROS1 fusion: ALK fusion.
    - L858R with T790M: EGFR common.
    - KRAS G12D with BRAF V600E: KRAS other.
  - The settings check doesn't look at the order, or at whether a group can ever win: a settings file with a
    broad KRAS group above KRAS G12C loads, and KRAS G12C then holds no one.
- **How often two main groups occur in one tumor (checked 2026-11-15; rechecked 2026-11-24):**
  - **Lung Cancer Mutation Consortium** (LCMC; Kris MG et al., JAMA 2014;311:1998-2006; read in full,
    supplement included).
    - Setting: 14 US sites, 2009-2012, metastatic adenocarcinoma. Testing was by hotspot genotyping, plus
      FISH (fluorescence in situ hybridization) for ALK and MET, not by NGS (next-generation sequencing).
    - 24 of 733 tumors tested for all 10 genes had drivers in two genes. 20 of the 24 involved PIK3CA or MET
      amplification, which are in none of this study's groups.
    - The supplement (eTable 5) lists the 27 two-gene tumors among all 1,007 patients tested. Only 2 pair two
      of this study's main groups, and both are EGFR common with ALK. None pairs EGFR or ALK with KRAS.
    - Kris counted two KRAS changes in one tumor as one gene: 4 of 245 KRAS tumors, 2 of them G12C with G12V.
    - Parts of three of Kris's genes are now in the fifth group: BRAF (V600E only); ERBB2 (all of Kris's ERBB2
      calls were exon 20 insertions); and, since Q3, EGFR's uncommon changes. Kris's MET was amplification by
      FISH, which stays in the reference. Kris didn't test ROS1, RET or MET exon 14 skipping.
  - **Gainor JF et al.** (Clin Cancer Res 2013;19:4273-4281; read in full): among 1,683 patients, mostly at one
    US center (2009-2012), one tumor (0.06%) had two of EGFR, KRAS and ALK (EGFR with KRAS). None of 75 ALK
    tumors had EGFR or KRAS.
  - **Higher rates** come from Asian cohorts, more sensitive assays and one Italian series, all read as
    abstracts only (C4):
    - Yang JJ et al. (Clin Cancer Res 2014): EGFR with ALK in 1.3% of 977 Chinese patients, 18.6% of the ALK
      tumors.
    - Won JK et al. (Ann Oncol 2015): EGFR in up to 15% of 91 ALK tumors once re-tested with very sensitive
      assays.
    - Ulivi P et al. (Clin Lung Cancer 2016, Italy): EGFR with ALK 1.6%, and ALK with KRAS 2.5%.
  - **Public data** (cBioPortal, a public cancer-genomics portal; not GENIE). One first sample per patient,
    grouped by the pipeline's own code on the current settings. Patient rows were read in memory and only
    counts kept. A second, separately written count gave the same numbers.
    - MSK's 647 stage IV lung adenocarcinomas (Jordan 2017's set): 3 match two of the four main groups. Two
      are EGFR common with a KRAS codon 61 change; one is KRAS G12C called beside G12F.
    - Across 3,625 distinct patients (three MSK sets that overlap, 3,059 distinct patients in 4,563 records,
      plus TCGA, The Cancer Genome Atlas):
      - 9 match two main groups: 3 EGFR common with KRAS other, and 6 KRAS G12C with another KRAS call.
      - EGFR common with ALK: 0. ALK with any other group: 0. EGFR common with KRAS G12C: 0.
      - No tumor matches three groups.
    - Patients who change group under another order:
      - ALK fusion before EGFR common: 0.
      - Both KRAS groups before ALK fusion: 0.
      - KRAS other before KRAS G12C: 1-3 per set, 6 distinct.
      - The fifth group before the KRAS groups (against Q2's decided place): 0-3 per set.
      - Every order of the four main groups (all 24, checked 2026-11-24): at most 5 in one set (3, 4, 5
        and 3 in the four sets). The most comes from putting KRAS other above both EGFR common and KRAS
        G12C, which moves every two-main-group tumor in the set.
    - Limits: these sets may share patients with BPC's MSK patients; they include samples taken after
      treatment; the panel-coverage rule wasn't applied, and the first sample is the lowest sample number, not
      the earliest report; and cBioPortal's spellings can differ from the release's.
- **Two KRAS calls in one tumor can be one change written twice (checked 2026-11-24).**
  - What happens:
    - KRAS G12F and G12Y each change two neighboring DNA letters of codon 12.
    - Written as two single-letter records, G12F reads as G12C plus G12V, and G12Y as G12C plus G12D.
    - Such a tumor matches both KRAS groups, and the draft order puts it in KRAS G12C. Its real change
      belongs in KRAS other.
    - A silent codon-12 call beside G12C could likewise spell G12W or a stop codon. Silent calls match no
      group, so such a tumor stays in KRAS G12C under any order.
  - The 6 public patients with KRAS G12C and another KRAS call:
    - TCGA's 3 are each a pair of neighboring-letter records with near-equal allele fractions (the share of
      reads carrying each change), which is what one two-letter change written twice looks like. TCGA is not a
      BPC center.
    - MSK's 3 are G12C with G12S at the same letter and G12C with G13D, both clearly two changes, and a G12C
      record overlapping a two-letter G12F record, which is unclear.
  - GENIE BPC writes both forms. In the local CRC v2.0-public release (counts only; counts under 11 aren't
    given, under the study's privacy rule):
    - 58 records span two or more letters, from all three centers.
    - 15 pairs of single-letter records sit at neighboring letters in one sample, most of them within one
      codon, also from all three centers.
    - Some of these pairs are in KRAS codon 12.
    - None touches G12C.
  - Whether two records sit on the same copy of the gene can't be checked from these files, and the
    pipeline's results table holds no positions or allele fractions, so the pipeline can't tell the two kinds
    apart.
- **Which driver dominates when two main drivers occur together: mixed (checked 2026-11-24).**
  - Pooled case reports (Lo Russo G et al., Oncotarget 2017;8:59889-59900; read in full):
    - Responses were slightly better on ALK drugs: 51% of 39 lines, against 43% of 53 lines on EGFR drugs.
      The authors call this descriptive, and suggest an ALK drug could come first.
    - An EGFR drug usually came first: 22 of the 23 patients who received both. The paper gives no reason, and
      testing order and drug dates may explain it: in one of the authors' own cases ALK was found only after
      progression, and crizotinib arrived in August 2011, years after the EGFR drugs.
  - Won 2015 (abstract): 7 of 8 partial responses on ALK drugs, 0 of 3 on gefitinib. Yang 2014 (abstract):
    8 of 10 responded to a first-line EGFR drug.
  - The BPC NSCLC cohort paper (Choudhury NJ et al., Clin Cancer Res 2023;29:3418-3428; read in full):
    - It describes a tumor that began with EGFR L858R, gained an EML4-ALK fusion on erlotinib, then an ALK
      resistance mutation on crizotinib. So a first test taken after an EGFR drug can carry an acquired ALK
      fusion, and that fusion can come to drive the tumor.
    - Its survival analyses used the earliest sequencing report, as this study does.
  - **EGFR with KRAS:** treated with EGFR drugs.
    - Whether KRAS blunts their benefit is inconsistent. In France, progression-free survival on first-line treatment
      (drug not named in the abstract) was 7.1 months with EGFR and KRAS against 14.9 with EGFR alone (p=0.02; Guibert
      N et al., J Thorac Oncol 2017, abstract). In a Chinese series, KRAS showed no clear effect, in small numbers
      (Zhuang X et al., Cancer Med 2019;8:2858-2866, read in full).
    - In public MSK data the KRAS change sometimes has the higher allele fraction, so EGFR may not always be
      the dominant driver.
- **Drug dates (FDA labels, read 2026-11-24):**
  - EGFR and ALK had labeled first-line drugs through the whole sequencing era:
    - crizotinib from August 26, 2011, for ALK-positive NSCLC in any line;
    - erlotinib first-line from May 14, 2013;
    - afatinib from July 12, 2013;
    - gefitinib first-line from July 13, 2015.
  - Osimertinib became first-line only on April 18, 2018, and alectinib on November 6, 2017.
  - KRAS had no drug until sotorasib, on May 28, 2021 (FDA announcement, Q5).
  - So the labels support EGFR and ALK above KRAS, but don't separate EGFR from ALK.
  - They don't explain KRAS above the fifth group either: ROS1 (crizotinib, March 11, 2016) and BRAF V600E
    (dabrafenib with trametinib, June 22, 2017) had labeled drugs first. That place was decided at Q2, which
    kept the draft's four main groups whole, and it affects 0-3 public patients per set.
- **How comparable studies handled two drivers:**
  - LCMC kept two-gene tumors as their own group.
  - Singal G et al. (JAMA 2019; Flatiron Health and Foundation Medicine data) analyzed each gene separately.
  - The BPC NSCLC cohort paper states no rule.
  - MSK's Jordan 2017 grouped by an actionability ranking from a knowledge base this study doesn't cite, so it
    isn't used here.
- **Pipeline facts (checked 2026-11-24):**
  - **The screen's overlapping-groups note gives one count:** eligible patients whose first test matches two
    or more of the five driver groups' rules, counted before precedence.
    - It counts same-gene overlaps too, such as L858R with T790M, and KRAS G12C with G13D.
    - A count of 1-10 shows as "<11", and 0 gives no note.
    - It is a note, so it blocks nothing.
    - The run publishes the same count, taken after the time-at-risk check, so the two can differ slightly.
    - No test covers either. (Since built, 2026-11-24: the note and the run's count are split into cross-gene and same-gene parts, each masked on its own, with tests.)
  - **Under Q3 = C the note mixes same-gene and cross-gene overlaps.** In MSK's stage IV set, 37 EGFR common
    tumors with one of Q3's EGFR calls (34 of them with T790M) sit with the 3 that match two main groups: 2
    EGFR common with a KRAS codon 61 change, and 1 KRAS G12C beside G12F, which is same-gene too. Q4 = A
    widens the overlap note's planned split, pipeline work before the lock, to separate same-gene overlaps (EGFR and KRAS) from cross-gene ones (C3).
  - **Sensitivity analyses (SAs) have two ways to leave tumors out by their driver calls.**
    - `exclude_overlap`, the CRC study's SA3 kind, leaves out tumors that match every group in a named list.
      Each SA holds one list, so several pairs need several SAs.
    - `exclude_from_group`, the CRC study's SA4 kind, leaves out patients of one group whose first test has
      one named kind of result.
    - Neither can leave out "any two of five".
  - **No cohort rule can leave double-driver tumors out of the primary analysis.** That needs new code.
- **Options:**
  - **A. Precedence as drafted:** EGFR common, ALK fusion, KRAS G12C, KRAS other, then Other recognized driver.
    - Settings only (the groups' note), plus the note check that every option changes (C3).
    - KRAS G12C holds every tumor with a G12C call and no EGFR common or ALK driver. A G12F or G12Y written as
      two records lands there too.
  - **B. Leave double-driver tumors out of the primary.**
    - New pipeline code: a cohort check plus a rule for which overlaps count. A rough estimate, not measured:
      40-80 lines and 8-12 tests, with the CRC lock kept intact.
    - Counting only the four main groups, it removes 9 of 3,625 public patients. 6 of them are KRAS G12C with
      another KRAS call, sometimes one change written twice; with same-gene overlaps set aside, it removes 3.
    - Counting the fifth group without setting aside the same-gene EGFR overlaps, it removes a quarter of
      EGFR common in MSK's stage IV set (39 of 153), and 4-19% in the other public sets. Those are mostly
      tumors first sequenced after an EGFR drug, which are the late entrants who carry the group's
      delayed-entry bias.
  - **C. A, plus an SA leaving out one named overlap.**
    - One SA needs no new code. EGFR common with KRAS needs `exclude_from_group`, since KRAS is two groups.
    - It would drop 0-2 patients per public set. So EGFR common's size in the SA would equal the primary's,
      or differ by 1-10; the screen then shows that size as a range, and the run as "not shown", with the
      group's survival at fixed times left blank.
    - The one overlap large enough to report exactly, EGFR common with Other recognized driver, would mostly
      test T790M tumors (34 of 37 in MSK's stage IV set), not two-driver tumors. Beside an exactly shown
      overlap note, its drop could be subtracted to reveal a small count.
  - **D. As drafted, but KRAS other before KRAS G12C.**
    - KRAS G12C then means G12C with no other KRAS missense or in-frame call at codon 12, 13 or 61 on the
      first test. KRAS other also holds the G12C tumors that have one, so it no longer means "without G12C".
    - A G12F or G12Y written as two records lands in KRAS other, where it belongs. A silent call beside G12C
      still stays in KRAS G12C.
    - The cost: a tumor with G12C and a second real KRAS change goes to KRAS other. That makes KRAS G12C
      narrower than its cited reason, sotorasib's indication for KRAS G12C-mutated NSCLC.
    - At BPC's centers the benefit isn't shown. In MSK's public sets D moves 3 patients: 2 clearly with two
      changes and 1 unclear. TCGA's 3, all likely one change written twice, are not from a BPC center, and the
      CRC release has no G12C pair.
    - Work: the order; the groups' note stating what both KRAS groups then hold; and the test that pins the
      order. KRAS other's except entry for p.G12C would then be all that keeps KRAS G12C from emptying, so a
      test should pin it. Tables would list KRAS other before KRAS G12C.
  - **E. ALK fusion before EGFR common.**
    - Settings, the same order test, and the reasons written in the settings note, in SA12's source and in Q14.
    - It moves no public patient.
- **Proposed answer (2026-11-24): A,** the draft order, with no overlap SA.
  - **Why A rather than D:**
    - KRAS G12C keeps its cited meaning: any tumor with a G12C call, as sotorasib's indication reads.
    - At BPC's centers D's benefit isn't shown: MSK's public sets give 2 tumors with two clear changes (D's
      cost) against 1 unclear. The CRC release does write some KRAS codon-12 changes as two records, but G12C
      is only 45 of its 570 KRAS codon 12-13 records, so its lack of a G12C pair is weak evidence either way.
    - A needs no extra definitions, and no group depends on one except entry to hold anyone, as KRAS G12C would
      under D.
    - Either way only a few patients move, between two groups treated alike in this era.
  - **Why EGFR before ALK stays:**
    - The public data move no one.
    - Both had labeled drugs, so the labels don't separate them.
    - With EGFR first, the rare tumors with both stay a small share of EGFR common, instead of a larger share
      of the smaller ALK fusion group. How much larger depends on the setting: 18.6% of ALK tumors in a
      Chinese cohort (Yang 2014, abstract), but none of 75 in Gainor 2013 and none in the public data.
    - An ALK fusion on a first test taken after an EGFR drug can be acquired.
    - The evidence on which driver dominates is mixed, and can't settle it.
  - **Before the lock (C3):**
    - Widen the overlap note's planned split so the note reports two parts: same-gene overlaps only (EGFR common with
      a Q3 EGFR call; KRAS G12C with KRAS other), and cross-gene ones (a tumor with both kinds counts as
      cross-gene). Mask each part on its own, and show the total only when neither part is masked, so no part
      can be worked out and the cross-gene part is never hidden to protect the other.
    - Add made-up-tumor tests for each pair of main groups, since no test now covers one.
  - **State in the plan:**
    - **The trigger.** At public rates the cross-gene part should be well under 11 (about 1-5 patients, a rough
      extrapolation from the public sets, not a measurement). If it shows 11 or more, the study author reviews
      Q4 when the readiness report is reviewed, before the plan lock and before
      any outcome is seen. Any change is a deviation from the locked settings: a new settings version, with
      its reason written in the deviations log by hand (the lock tools add a log line only for plan versions
      after the first).
    - **The limitations.** Precedence labels a tumor by its first-listed driver, not by the driver that
      dominates it. A G12F or G12Y written as two records, or a silent call beside G12C, is read as KRAS G12C,
      and the pipeline can't tell such a tumor from one with G12C and a second change.
    - **The citations.** Cite the FDA labels, not a knowledge-base ranking, for EGFR and ALK above KRAS.
  - **Not seen in BPC's own output:** how many KRAS G12C tumors carry another KRAS call. The planned same-gene
    part mixes them with the far larger EGFR part, and the trigger reads only the cross-gene part. A separate
    masked count of them would be new screen work; it is optional, since either order affects few patients.
- **Provisional answer (2026-11-15): A.**
  - The order is EGFR common, ALK fusion, KRAS G12C, KRAS other, Other recognized driver, then the reference.
  - No overlap SA.
  - The study author's own check: EGFR before ALK, which the evidence can't settle; and A against D, which
    trade a misreading for a narrower definition, each affecting very few public patients.
  - The proposed answer above (2026-11-24) is A as well, with the before-lock work and the statements added.
- **After Q3 = C (2026-11-23; counts rechecked 2026-11-24):** no answer changes, but EGFR common and the fifth
  group often overlap.
  - In MSK's public data, 37 of 153 stage IV EGFR common patients (24%) also carry one of Q3's EGFR calls: 34
    T790M and 4 E709K, with one tumor carrying both. So the overlapping-groups note rises from 3 to 40 there.
  - Among first samples taken before any lung therapy (456 of the 647), only 4 of 84 EGFR common patients
    carry one, and 1 has T790M. BPC's share depends on how often its first test followed an EGFR drug (Q3).
  - Precedence keeps these tumors in EGFR common, and the screen is to report them apart from the other
    overlaps (C3).
  - SA3 (co-mutants) stays out. Q4's decision gives the reason in the analyses' source: the four main groups'
    drivers rarely co-occur (9 of 3,625 public patients, none with ALK), and EGFR common tumors with a Q3 EGFR
    call, which are common, stay EGFR common by precedence.
- **Decided (2026-11-24) by the study author: A, as proposed.**
  - The draft order stays: EGFR common, ALK fusion, KRAS G12C, KRAS other, then Other recognized driver and
    the reference. No overlap SA, so SA3 stays out.
  - `genotype.groups`' source gives the reasons: the FDA labels for EGFR and ALK above KRAS; how rarely the
    main groups co-occur (Gainor, Kris and the public data); why EGFR comes before ALK; and why D was not
    taken. Its note gives the limitations and the trigger. The analyses' source gives SA3's reason, and their
    note records that SA3 stays out.
  - Written into the settings 2026-11-24, with 38 tests on made-up tumors covering each pair of
    main groups (C3). `genotype.groups` stayed "draft, decision pending" then, since Q5 and the MET and ERBB2
    scope were still open; it was marked decided later on 2026-11-24, once they and the fusion rows were decided.
  - Before the lock (C3): the overlap note's split into same-gene and cross-gene parts, each masked on its
    own, with the total shown only when neither part is masked; optionally, a part of its own for KRAS G12C
    tumors with another KRAS call. (The split was built 2026-11-24; the optional KRAS part went with Q5 = D, below.)
  - The trigger, at the review of the readiness report: a cross-gene part of 11 or more means reviewing Q4 there, before the
    plan lock; any change is a deviation from the locked settings.
- **After Q5 = D (2026-11-24):** the two KRAS groups are one, KRAS mutant, so the order reads EGFR common, ALK
  fusion, KRAS mutant, then Other recognized driver, and option D above is moot.
  - In `genotype.groups`' source, the public count of tumors matching two main groups becomes 3 of 3,625 (all
    EGFR common with KRAS), and the sentences on sotorasib's indication and option D go. SA3's reason in the
    analyses' source gives the same count.
  - In its note, the two-record limitation goes; two KRAS calls in one codon that may together spell a stop
    codon (a G12C or G13C call with a silent call, or Q61R with Q61*) are still read as KRAS mutant (Q5's
    limitation).
  - The overlap note's KRAS same-gene part and its optional KRAS part go (C3).
  - `tests/test_q4_precedence.py` is rewritten for one KRAS group (36 tests).

### Q5. KRAS other as its own group
- **Draft:** yes, so non-G12C KRAS tumors stay out of the reference: KRAS G12C and KRAS other as two groups.
- **Alternative:** fold them into the reference.
- **What Q5 now covers (updated 2026-11-24):**
  - **Part 1: one KRAS group or two.** Option B (folding KRAS other into the reference) is ruled out by Q2: the
    reference is "No recognized driver", and Lindeman 2018's abstract names KRAS among the genes for larger
    panels.
  - **Part 2, found 2026-11-24: which KRAS changes count, and what the plan says is left in the reference.**
    The answer to part 1 doesn't settle it.
- **What the KRAS rules read now (checked 2026-11-24, in the code and on made-up tumors):**
  - KRAS G12C takes the exact label p.G12C, whatever its variant class.
  - KRAS other takes a KRAS call whose class is Missense_Mutation, In_Frame_Del or In_Frame_Ins, whose label
    spans codon 12, 13 or 61, and which isn't p.G12C.
    - So G12F, p.G12_G13delinsVC and p.Q61_E62delinsHK count.
    - A146T, K117N, A59T, L19F, Q22K, a splice label and a blank label go to the reference.
  - How an insertion is written decides its group: p.A11_G12dup, p.G12dup and p.G13dup count, while
    p.G10dup, p.G10_A11dup and p.V9_G10dup don't. No public lung set below has a KRAS call classed as an
    in-frame insertion or deletion (two-codon delins changes, classed as missense, do occur); the CRC release
    has fewer than 11 p.G10dup records.
  - The class must match exactly: a G12D with a blank or padded class goes to the reference, but a G12C
    doesn't. In the CRC release the 597 KRAS records with a protein change at codons 12, 13 and 61 are all
    clean single-codon Missense_Mutation calls (the only others there are silent, fewer than 11), and
    the checks before the lock cover trimming and odd spellings (both built 2026-11-24: matching now ignores spaces around the gene and the class, so a padded class no longer sends a call to the reference, and the screen counts the eligible patients whose first test has a call in a driver gene that no rule reads because of an odd or blank class or a blank or codon-less label).
  - KRAS other's except entry for p.G12C places no one under Q4's order, since KRAS G12C comes first. It keeps
    a lone G12C from counting as an overlap in the screen's note. No test pins it.
  - **The transcript.** The CRC release numbers all 684 KRAS records on NM_033360 / ENST00000256078 (KRAS4A),
    from all three centers. The more common reference, NM_004985 (KRAS4B), has the same protein through codon
    150, so no codon a rule could name depends on it. The settings name no KRAS transcript.
- **Group sizes (public data, not GENIE; projected, checked 2026-11-24):**
  - Stage IV shares in public MSK sets: KRAS G12C 11.2-11.6%, KRAS other 13.1-13.9% (lung_msk_2017: 75 and
    90 of 647).
  - In the MSK sets KRAS other is about 70% G12V, G12D and G12A; codon 13 changes are 15-22%, codon 61
    changes 7-9% (TCGA: 80%, 11% and 4%).
  - BPC's primary cohort projects to about 615 patients (range 545-685), so KRAS G12C to about 77 (55-103) and
    KRAS other to about 92 (65-130). The chance of either falling under 30 is negligible. Margins are thinner
    in SA1 (first report within 6 months of diagnosis) and SA7 (adenocarcinoma only), but still likely
    above 30.
  - Choudhury 2023's 13% G12C and 18% "KRAS non-G12C" are shares of all 1,846 BPC NSCLC patients (every stage
    and histology, UHN included), with a wider definition of a KRAS driver. They are not KRAS other's expected
    share.
- **Survival and treatment in this era, G12C against other KRAS (checked 2026-11-24):**
  - **Overall survival doesn't differ.**
    - At MSK, sequenced 2014-2018, with patients entering at the sequencing date: median 13.4 months for
      G12C, 13.1 for other KRAS, p=0.96 (Arbour 2021, read in full). It very likely shares patients with BPC's
      MSK part, so it previews BPC more than it confirms it.
    - A meta-analysis of 14 studies: hazard ratio 1.03 (0.84-1.26) against other KRAS; 0.92 in advanced
      disease; 1.06 in nonsquamous-only studies (Wankhede 2023, read in full). Its "poor prognosis" headline
      compares G12C with KRAS wild type.
    - The same in LCMC (El Osta 2019) and at MSK in 2005-2011 (Yu 2015), both read in full, and in Flatiron
      Health and Foundation Medicine data (Lee 2022): G12C 11 months, G12V 10, G12D 12.
  - **Treatment response:** chemotherapy showed no consistent difference (Ruppert 2020 read in full; the others
    abstracts only). On checkpoint inhibitors Arbour 2021 found similar response (26% vs 28%); two national cohorts on
    first-line immunotherapy, alone or with chemotherapy, found no significant difference (Justeau 2022, France, PD-L1
    50% or more; Noordhof 2023, the Netherlands Cancer Registry, 2019-2020).
  - **Who they are:** 1% of G12C patients had never smoked, against 10% of other KRAS patients. G12C tumors
    have a slightly higher tumor mutational burden (8.8 vs 7.0 mutations per megabase) and are more often
    PD-L1 50% or higher (36% vs 27%). STK11, KEAP1 and TP53 co-mutations are about as common (Arbour 2021).
  - **The G12C drugs came after follow-up.**
    - Sotorasib was approved May 28, 2021, and adagrasib December 12, 2022, both for patients who had had at
      least one prior systemic therapy (Drugs@FDA).
    - The trials began during follow-up: CodeBreaK 100 on August 27, 2018, with DFCI, MSK and Vanderbilt among
      its listed sites, and KRYSTAL-1 on January 15, 2019 (ClinicalTrials.gov).
    - Trial drugs show only as "Investigational Drug", so G12C-inhibitor use after August 2018 can't be
      seen. It falls after entry, since every first test was in 2014-2017.
  - **When follow-up ended:** August 31, 2020, for the consortium's 2021 analysis of this cohort (Kehl 2021).
    Whether v2.0-public keeps that date is to confirm at download (Q7 and C1 depend on it).
  - **Delayed entry by subtype:** no study reports time to sequencing, or treatment before it, for G12C
    against other KRAS. The subtype is unknown until the first test, and no G12C trial existed before August
    2018, so the first test's timing couldn't target G12C. Public proxies are inconclusive: in one MSK set the
    share whose first sample followed lung therapy was 15% against 24% (p=0.17); in another, the share with
    targeted therapy before the sample went the other way (8% against 6%, p=0.23).
- **How comparable studies grouped KRAS (checked 2026-11-24):**
  - The survival and delayed-entry analyses of BPC NSCLC data read here used one KRAS group: Choudhury 2023's survival
    analysis (Figure 3A, split only by STK11 and KEAP1) and Kehl 2024. So did Singal 2019 in Flatiron data (both read
    in full). Lee 2022, also in Flatiron data, split G12C (below).
  - Choudhury 2023 splits G12C only in its descriptive count of targets. Brown 2022 has no KRAS group in NSCLC.
  - The studies that split G12C (Arbour 2021, Lee 2022) did so because of G12C inhibitors, and found no
    survival difference.
  - The CRC study's RAS-mutant group joins KRAS and NRAS at codons 12, 13, 59, 61, 117 and 146, the set that
    ruled out anti-EGFR antibodies in colorectal cancer (Allegra 2016, abstract): a colorectal treatment rule.
  - The design plan names KRAS G12C only as an example ("groups such as"), and never names KRAS other.
- **What two groups cost (checked 2026-11-24, on made-up data only):**
  - A simulation with no true difference between groups: KRAS halves of 80 and 100 patients against one
    group of 180, a reference of 190, and delays near Brown's outer quartiles but with a longer median
    (about 3.2 months against 2.34).
  - Each KRAS group's own bias had an interval about 25-40% wider than the merged group's.
  - A "material" RMST-gap label (Q8's 2-month bar) arose by chance in about 25-30% of runs for each KRAS
    group's comparison, against 21% for the merged group's. So the chance that at least one KRAS comparison
    is labeled roughly doubles. With delays of median about 1.3 months the rates fall (about 13% against
    9%). Brown's median lies between the two settings, so the rates depend on the delays.
  - Two groups also add about 11 labeled comparison rows across the analyses, five more group pairs in pass
    3b's balance check (15 against 10), and a higher chance that the stability rule adds a conditional
    contrast for the smaller group.
  - The single-comparison rate itself, about 21-30% with no true difference between groups, bears on Q8's
    bars for every group, not only KRAS (Q5 → Q8).
- **Pipeline facts (checked 2026-11-24):**
  - **No analysis kind joins two groups.** Under two groups, a merged-KRAS view needs new code (a rough
    estimate: 70-120 lines and 10-15 tests).
  - **The reverse needs no code.** Under one group, an `exclude_from_group` SA can show "KRAS G12C without
    another KRAS call" against the reference. Checked on made-up files by the screen and through R
    (2026-11-24).
  - **One group changes values:** `genotype.groups` (two entries become one) and `smallest_group.if_short`
    (two keys become one, or the settings are refused). 17 existing test cases fail, Q4's decided text about
    KRAS G12C and about why Q4's option D was not taken must be rewritten, and so must the design plan's
    example and the README. If the one group is written as a single rule, its except entry for p.G12C must go,
    or every lone G12C silently lands in the reference.
  - **Two groups change no value:** two tests that look for "TO DECIDE: question 5" change.
  - **No `made_by` becomes decided either way.** `genotype.groups` still waits on Q2's MET and ERBB2 scope and
    on the fusion-row question. The groups' note doesn't list the fusion-row question as open, and it says
    "Every ROS1 or RET fusion row counts" as if decided. (Both were decided later on 2026-11-24: the MET and ERBB2 scope, with none of the optional changes, and the fusion rows, as option C, which leaves out the intragenic rows; `genotype.groups` is now decided.)
  - **Coverage:** the panel files list genes only, so widening KRAS other's codons changes no one's coverage.
  - **The download check** reads only the `variants` labels, so it checks that p.G12C occurs somewhere in the
    release (in any gene). It never reads codons or except entries. (Since 2026-11-24 the label check is gene-aware, and a per-rule count after download applies each rule's codons and except entries.)
- **What the reference holds unstated (found 2026-11-24; under any option):**
  - KRAS changes outside codons 12, 13 and 61, such as A59, K117, A146, L19F and Q22K. Lab studies show some of them
    (K117N, A146T, L19F) activate KRAS, in some assays less strongly than codon 12 changes; A59 was not tested (Smith
    2010, Janakiraman 2010 and Poulin 2019, read in full). They occur in 0.4-0.9% of public patients, projected to
    fewer than 11 in BPC.
  - NRAS changes at codons 12, 13 and 61, mostly Q61: 0.5-1.75% of public patients, projected to about 12 or fewer in BPC.
    HRAS changes add about 0.1-0.2%. Lindeman 2018 makes no statement on either (it lists NRAS only among emerging
    markers; C5).
  - KRAS amplification, which the pipeline doesn't read (the copy-number files aren't used): 1.7-5.7% of
    tumors in public data, some of them in the reference.
  - Together, KRAS changes at codons 19, 22, 59-60, 117 and 146 and NRAS and HRAS changes at codons 12, 13
    and 61 are 2.6-6.8% of the reference in public lung sets, before KRAS amplification. None is stated in
    the settings, unlike the EGFR, ERBB2, MET and BRAF changes left in the reference.
- **Options, part 1 (one KRAS group or two):**
  - **A. Two groups, as drafted.** Settings text only; the two note checks change. Each KRAS group is less
    precise, with more chance labels (above), and a merged-KRAS line beside them would need new code.
  - **C. One "KRAS mutant" group.** More precise, with fewer chance labels; follows how the BPC survival
    analyses treated KRAS. Q4's stated misreading then shrinks: a G12F or G12Y written as two records is a
    KRAS mutant tumor either way, and only a G12C call beside a silent call in the same codon (which may spell
    a stop codon) is still read as a KRAS driver. The overlap note loses its KRAS same-gene part. It drops
    the design plan's example and needs the changes above. Chosen now it isn't a deviation (the plan says
    "such as"); after the settings lock it would be one.
  - **D. C, plus an SA showing "KRAS G12C without another KRAS call".** Keeps a G12C view as a secondary
    analysis with settings only, run through R on made-up files. Its G12C is narrower than A's. The SA reruns
    passes 1 and 2 with labels, so it adds a G12C comparison that can draw a chance label, in a group smaller
    than A's.
- **Options, part 2 (which KRAS changes count):**
  - **K. Keep codons 12, 13 and 61,** and state in the groups' note what stays in the reference: other KRAS
    changes, NRAS and HRAS, and KRAS amplification. Name the KRAS transcript.
  - **W. Widen KRAS other to codons 12, 13, 59, 61, 117 and 146** (under C or D, the KRAS mutant group), the
    CRC study's set, with the coverage rule's KRAS codons to match. About 0.2-0.5% of public patients would
    leave the reference (projected for BPC: fewer than 11). KRAS changes at other codons (such as L19F, Q22K,
    T58I and G60V), NRAS, HRAS and KRAS amplification would still be stated. The codon list rests on a
    colorectal guideline and lab studies.
- **Proposed answer (2026-11-24): D with K:** one KRAS group in the primary analysis, plus an SA for KRAS
  G12C.
  - **Why one group in the primary:**
    - In this era no survival difference was found between G12C and other KRAS tumors, and the BPC survival
      analyses read here used one KRAS group.
    - One group of about 169 (77 and 92 projected) gives a more precise bias estimate. With one KRAS
      comparison in the primary instead of two, the chance of a KRAS "material" label with no true difference
      roughly halves (above).
    - Q4's stated misreading shrinks to a G12C call beside a silent call in the same codon (option C).
  - **Why the G12C SA:** KRAS G12C is the design plan's named example and the group the sotorasib and
    adagrasib labels define. The SA keeps a view of it, read beside the primary, with settings only. Its G12C
    is narrower than A's: tumors that also have another missense or in-frame KRAS call at codon 12, 13 or 61
    are left out (a G12C with A146T or a silent call stays). Its tables still name the group KRAS mutant.
  - **What it costs:**
    - Q4's decided text about the two KRAS groups is rewritten. The order becomes EGFR common, ALK fusion,
      KRAS mutant, then Other recognized driver, and the sentences about sotorasib's indication and Q4's option
      D go. The public count of tumors matching two main groups falls from 9 to 3 of 3,625 (the 6 KRAS pairs
      become one group's), in `genotype.groups`' source and in SA3's reason in the analyses' source. The
      two-record limitation shrinks to the silent-call case. Q4's trigger and its first-listed-driver
      limitation stay.
    - 18 test cases change: the 17 that read the two KRAS groups, and Q3's note check, which looks for "TO
      DECIDE: question 5". The new SA breaks none. The overlap note's planned split (C3) loses its KRAS same-gene part, and the
      design plan's example and the README are updated.
    - The SA was run through R on made-up files (2026-11-24, a test copy of the settings with D written in). It kept
      exactly the G12C-only tumors, and its rows reached the published tables. Every other group's survival
      estimates repeat the primary's, and their hazard ratios shift a little, since all groups share one Cox
      model.
    - Chosen now it isn't a deviation, since the design plan says "such as".
  - **A is the alternative** if keeping KRAS G12C as a primary group matters more than precision.
    - Under A, the plan states that the two KRAS groups are expected to show similar delayed-entry bias, so a
      label difference between them is read as chance, a timing artifact or a rule problem.
    - A changes no setting value.
    - Its G12C estimate may interest anyone building a real-world G12C comparison group from data like
      these, though no source here shows the need: the labels' patients start after a first treatment,
      later than either of this study's clocks.
  - **Why K:**
    - Like Q2 and Q3, it widens a rule only where a named list asks for it, and states the rest. No guideline read
      here defines which KRAS changes count in lung: Lindeman 2013 names codons 12 and 13 only as easy to test, and
      Lindeman 2018's full text (read since, C5) doesn't say which count either; it lists NRAS among emerging markers,
      with no statement. W's codons come from a colorectal list.
    - NRAS stays in the reference either way, so widening KRAS alone would clean only part of it.
    - Only a few patients are affected.
  - **What it writes (under D):**
    - `genotype.groups`: one "KRAS mutant" group with two rules, p.G12C, and KRAS Missense_Mutation,
      In_Frame_Del or In_Frame_Ins at codons 12, 13 and 61. The except entry goes, since it would place no
      one. The source gets Q5's reasons and the rewritten Q4 paragraph. The note gets the RAS changes left in
      the reference and the KRAS transcript. The TO DECIDE line drops question 5 and gains the fusion-row
      question (end of the dry run), which was then open under any option (decided 2026-11-24, option C). The group count changes where the
      settings state it: "a fifth group" in the source, "the five groups" in the note, and "the five groups'
      drivers" in `reference`'s source, a decided entry.
    - `smallest_group.if_short`: "KRAS mutant: describe" in place of the two keys (Q13 was then still open; decided 2026-11-24, it keeps "describe").
    - `analyses`: a new SA, SA13 (the next free id), "KRAS G12C only": an `exclude_from_group` subset that
      leaves out KRAS mutant tumors with a KRAS call matching the second rule other than p.G12C. Its rule
      keeps the except entry for p.G12C: without it, the SA loses its G12C tumors, and the settings check
      doesn't notice (checked on made-up files).
    - Tests: the 18 cases above change. New tests cover the SA and check that KRAS A146T, K117N and NRAS
      Q61K land in the reference.
    - Docs: the questions document's Q5 entry (which then offered only "fold into the reference"; updated 2026-11-24) and its Q4
      banner and entry (the order and the two-record limitation), the README and the design plan's example.
    - Under A instead: the two note checks, a test pinning that a lone p.G12C matches only KRAS G12C, the same
      reference tests, the note text and the docs.
  - **Stated limitations (either way):** the RAS changes left in the reference, and G12C-inhibitor trial use
    after August 2018, which the release masks.
- **Provisional answer (2026-11-15): A,** two KRAS groups.
  - If the screen shows G12C short, it is described; merging could then be a deviation, decided before any
    outcome is seen.
  - The study author's own check: is there a survival reason, in this era, to treat G12C apart from other
    KRAS changes?
  - The proposed answer above (2026-11-24) answers that check: no survival difference was found, so it puts
    one KRAS group in the primary analysis and gives KRAS G12C an SA.
- **Decided (2026-11-24) by the study author: D with K, as proposed.**
  - One KRAS group, KRAS mutant, with two rules: p.G12C, and KRAS Missense_Mutation, In_Frame_Del or
    In_Frame_Ins at codons 12, 13 and 61. The except entry goes. `smallest_group.if_short` names KRAS mutant
    ("describe", pending Q13; kept when Q13 was decided, 2026-11-24).
  - SA13, "KRAS G12C only": an `exclude_from_group` subset that leaves out KRAS mutant tumors with a KRAS call
    matching the second rule other than p.G12C. Its own rule keeps the except entry for p.G12C.
  - The codons stay 12, 13 and 61. The groups' note states the RAS changes left in the reference (KRAS
    outside those codons, NRAS and HRAS, KRAS amplification) and names the KRAS transcript, NM_033360 /
    ENST00000256078.
  - `genotype.groups`' source records Q5's reasons and rewrites Q4's KRAS text (Q4, after Q5 = D). The note's
    TO DECIDE line drops Q5 and names the fusion rows. `genotype.reference`'s source no longer counts five
    groups. `genotype.groups` and `analyses` stay "draft, decision pending" (both since decided, 2026-11-24: `genotype.groups` with the fusion rows and Q2's ERBB2 and MET scope, `analyses` with C2).
  - Written into the settings 2026-11-24, with 30 tests in `tests/test_q5_kras.py`; the Q4 pair
    tests rewritten (36); four cases in the Q2 and Q3 tests updated (C3).
  - Stated limitations: one KRAS group in the primary; the RAS changes left in the reference; two KRAS calls
    in one codon that may spell a stop codon, read as KRAS mutant; G12C-inhibitor trial use after August
    2018, which the release masks.
  - Before the run: the two pipeline faults found here (C3) are to be fixed (fixed 2026-11-24, with tests).

### Q9. What counts as another primary of this cancer
- **Draft:** "Non Small Cell Lung Cancer" and "Lung Cancer, NOS".
- **Open:** "Small Cell Lung Cancer".
- **What it affects:** the labels set the `other_primary_same_cancer` flag. A biomarker analysis uses that flag
  to skip pathology reports that might belong to another lung primary. If PD-L1 is out (Q10), the flag is
  only described.
- **What the code shows (checked 2026-11-15):** with PD-L1 out, the labels reach the results nowhere. They're
  used in four places:
  - the `other_primary_same_cancer` flag, which only a biomarker analysis's `exclude_if` reads;
  - which pathology specimens a pathology result is read from, but the NSCLC spec reads none
    (`pathology_results: []`);
  - two download checks: a specimen label of this cancer appears in the pathology file, and the non-index
    file has no near-spellings;
  - a third download check, "Non-index cancers at this cancer's site codes are typed as this cancer".
- **A pipeline gap found:** that third check FAILs if any non-index cancer at site C34 carries another type,
  for example a separately recorded small cell lung cancer. Its only purpose is to protect a biomarker
  analysis's exclusion, and this study now has none. So it could stop the download check (no FAIL is
  allowed) over something that doesn't matter here. Fix: run it only when an analysis reads the flag, and
  otherwise report it as skipped, with the reason.
- **Options:**
  - **A. Keep the draft's labels, and make the fix.**
  - **B. Add "Small Cell Lung Cancer" to the labels.** That passes the check for those cancers, but it
    misdescribes "this cancer", and any other type at C34 would still fail.
- **Proposed answer: A.** The labels name this cancer accurately, and the fix removes a check that doesn't
  apply.
- **Provisional answer (2026-11-15): A.**
  - The draft's labels stay.
  - Pipeline work: the site-code check runs only when an analysis reads `other_primary_same_cancer`, and is
    otherwise reported as skipped with the reason.
  - Nothing to decide. A separately recorded small cell lung cancer changes no patient's group or result.
- **After Q1 = B (2026-11-23):** unaffected. An index tumor of small cell histology was left out by the
  histology rule before and after Q1, so Q9 concerns only separately recorded cancers.
- **Checked again 2026-11-24, in the code:** with no analysis reading `other_primary_same_cancer`, the
  site-code check and the near-spelling check are skipped with the reason, and the labels change no patient
  (the NSCLC spec reads no pathology results). The one label check that still runs, "a specimen label of this
  cancer appears in the pathology file", fails only if no listed label appears at all.
- **Proposed answer (2026-11-24): A, marked decided.** `source.genie_bpc.cancer_type_labels` keeps its value.
  Its note says the question reopens if an analysis that leaves out other lung primaries is turned on.
- **Decided (2026-11-24) by the study author: A.** The labels stay,
  marked decided; written 2026-11-24.

### Q7. The RMST horizon
- **Draft:** 3 years, as in the CRC study.
- **Alternative:** 2 years.
- **To check:** whether 3 years is supported by follow-up in the smaller groups. That is known only from the
  data. The stability rule doesn't check it: it decides where a corrected curve can start, not how far it
  reaches (corrected 2026-11-16; this answer first said the rule handled thin risk sets near the horizon).
- **What RMST at a horizon is:** the average months alive within the first so many years. Its ceiling is the
  horizon itself, 36 months at 3 years.
- **Evidence (checked 2026-11-15):**
  - **FLAURA overall survival** (Ramalingam SS et al., N Engl J Med 2020;382:41-50): median 38.6 months
    with osimertinib versus 31.8 with first-generation EGFR drugs; 54% versus 44% alive at 36 months.
    The draft cites FLAURA by Soria et al. 2018, which reported progression-free survival. The overall
    survival citation belongs in the settings' source.
  - **ALEX overall survival** (Mok T et al., Ann Oncol 2020; volume and pages to confirm): 62.5% alive at 5
    years with alectinib versus 45.5% with crizotinib; median not reached versus 57.4 months.
  - **Brown et al.:** EGFR-mutant median 31.2 months from first-line erlotinib or gefitinib, adjusted for
    delayed entry.
  - **Follow-up:** the release guarantees at least 2 years of possible follow-up after sequencing. Three
    years is not guaranteed for patients sequenced late in 2017; that depends on when curation ended, which
    isn't known before download. The consortium's 2021 analysis followed this cohort through August 31, 2020
    (Kehl 2021, found at Q5); whether v2.0-public keeps that date is to confirm at download.
- **Considerations:**
  - **At 2 years**, most EGFR and ALK patients are still alive, so their RMST sits near the 24-month ceiling
    whether delayed entry is corrected or not. That squeezes the very difference the study measures.
  - **At 3 years** there is room below the ceiling, but the risk set is thinner. Where few patients remain
    at risk near the horizon, the estimate is less precise, and its bootstrap interval shows that.
  - **The CRC study used 3 years,** so the same horizon lets the two studies be compared.
  - There is no sensitivity-analysis kind for a second horizon, so "both" would need pipeline work.
- **Options:** A. 3 years (the draft); B. 2 years.
- **Proposed answer: A.**
- **Provisional answer (2026-11-15): A, 3 years.**
  - Thin risk sets near the horizon show as wider intervals; no rule set in advance trims them.
  - The settings' source gains the FLAURA overall survival paper.
  - The study author's own check: is 3 years sensible across groups whose survival ranges from about 1 year
    to 5 or more?
- **After Q1 = B (2026-11-23):** no answer changes. The "about 1 year" end is the nonsquamous reference
  without a driver (Ellis et al.'s nonsquamous baseline median is about 13 months; see Q8), so 3 years still
  fits.
- **After Q2 = C (2026-11-23):** no answer changes. The reference is now "No recognized driver". Its likely
  median is below Ellis et al.'s 13 months, which is for unselected nonsquamous patients: roughly 9-12
  months. The 3-year horizon still fits.
- **Checked 2026-11-24:**
  - With follow-up to August 31, 2020 (Kehl 2021, the consortium's cut; to confirm in v2.0-public), a report
    on December 31, 2017 leaves 32 months from the report. 36 months from diagnosis needs a report by about
    November 10, 2017 at Brown et al.'s median delay (2.34 months).
  - So about 3% of patients fall short of 36 months from diagnosis, each by 4 months or less, and are censored
    there like anyone still alive at the end of follow-up. Patients reported in 2014-2016 carry the 36-month
    tail.
  - S2, timed from the start of first-line treatment, has fewer patients near 36 months.
  - ALEX overall survival is Mok T et al., Ann Oncol 2020;31(8):1056-1064.
  - Nothing found since 2026-11-15, Q5 included, changes the answer.
- **Proposed answer (2026-11-24): A, 3 years.** The settings' source cites the FLAURA and ALEX overall
  survival papers and states the late-2017 shortfall.
- **Decided (2026-11-24) by the study author: A, 3 years.** Written
  2026-11-24.

### Q8. What counts as material bias
- **Draft (from the CRC study):**
  - 2 months for RMST;
  - 3 months for a median;
  - a 10% change in a hazard ratio;
  - 2 months for a change in an RMST gap.
- **Possible source for lung-specific bars:** ASCO's clinically meaningful improvements for NSCLC trials
  (Ellis LM et al., J Clin Oncol 2014;32:1277-1280), to be checked.
- **Evidence (checked 2026-11-15):**
  - **The CRC plan's basis** (SAP v1.0, section 11, read only): the bars are the study author's judgment,
    with one stated reason. The RMST bar is lower than the median's because 3-year RMST is capped at 36
    months and so moves less. No outside source is cited.
  - **Ellis et al. is confirmed** as J Clin Oncol 2014;32:1277-1280. A review summarizing it gives NSCLC's
    clinically meaningful improvement as at least 20% in median overall survival, roughly 3-4 months. The
    paper's own figures for each histology are still to read in the full text.
  - **The row that applies (added 2026-11-23):** with a nonsquamous primary (Q1 = B), it is Ellis et al.'s nonsquamous
    row (two open reprints of its table; C4): a baseline median of about 13 months, a gain of 3.25-4 months, and a
    hazard ratio of 0.76-0.80. The squamous row (about 10 months, a gain of 2.5-3 months) no longer applies.
  - **For scale:** Brown et al. found a 12.0-month overestimate of the overall median in stage IV NSCLC, far
    beyond any of these bars. So the bars matter mostly for single groups and comparisons, not for the cohort
    as a whole. Their population is not stated to be nonsquamous (Q14).
- **The reasoning a source gives:** bias as large as a clinically meaningful treatment effect is material,
  because it could make an ineffective treatment look effective.
- **Options:**
  - **A. Keep the CRC bars** (3 / 2 / 10% / 2). The 3-month median bar sits just below the nonsquamous row's
    3.25-4 months, so it is a slightly stricter bar that flags more bias as material.
  - **B. Smaller bars,** because NSCLC survival is shorter. The nonsquamous row doesn't support going below
    3.25 months.
  - **C. Relative bars,** such as 20% of the corrected median, matching ASCO's relative framing. This needs
    pipeline work (the settings take months only), and it makes the CRC comparison harder.
- **Proposed answer: A,** with Ellis et al. added as the source.
- **Provisional answer (2026-11-15): A,** the CRC bars (3 / 2 / 10% / 2).
  - Once Q8 is decided, the settings' source cites Ellis et al.'s nonsquamous row by name for the median bar.
  - The study author's own check: are 3 months of median and 2 months of RMST the smallest differences worth
    acting on?
- **Open (the study author's choice, added 2026-11-23):** keep the 3-month median bar (stricter, and
  comparable with the CRC study) or use 3.25 months, the low end of the nonsquamous row. The settings accept
  any number of months.
- **After Q2 = C (2026-11-23): no bar changes.** The reference is now driver-negative, so its median is likely
  below Ellis et al.'s 13 months (an unselected nonsquamous row). A 3-month bar is then a larger share of the
  reference's median, a point toward keeping 3 rather than 3.25. The choice above stays open.
- **Found at Q5 (2026-11-24), on made-up data only:** with no true difference between groups (each group's
  own bias was real and alike), groups of 80-190 patients and delays with a median of about 3.2 months
  (Brown et al.'s is 2.34), a single comparison's RMST-gap change passed the 2-month bar about 21-30% of the
  time (about 9-13% with a median of about 1.3 months). So at these sizes, with nothing to find, a
  "material" label on one comparison, with an interval that crosses the bar, is common. This affects every
  group, not only KRAS; how Q8 should answer it is open.
- **Checked 2026-11-24, in the code and on made-up data:**
  - Labels are given estimate by estimate (`R/bias.R`): "not material" under the bar; "clearly material" when
    the estimate and its whole interval are past it; "material" otherwise. The pipeline gives no overall
    verdict, so how a label is read is the plan's text.
  - The CRC plan (section 11) counts either label as material bias. The CRC study's results (not yet
    published) found both comparisons "material" that way (RAS-mutant's RMST-gap change 2.7, interval 0.6
    to 5.8; BRAF V600E's HR ratio 1.15, 0.93 to 1.39), neither "clearly material".
  - With no true difference between groups, the RMST-gap change passed 2 months 22-30% of the time with long
    delays (median about 3.2 months) and 8-11% with short ones (about 1.3). Getting near 5% would need a bar
    of about 5 months, more than the clinically meaningful gain itself. The HR-ratio change passed 10% only
    2-7% of the time. "Clearly material" arose by chance about 2% of the time (rough).
  - The plan's settings table prints each choice's source, not its note, so a reading rule must be in a
    source and in the questions document.
  - Ellis et al.'s own table couldn't be read (publisher 403, not in PMC); its nonsquamous row is named through two
    open reprints of its table (C5).
- **Proposed answer (2026-11-24): A's bars with a stated reading (B').** The bars stay 3 / 2 / 10% / 2 months
  and both label rules are unchanged (no code). For the two comparison rows (HR ratio and RMST-gap change),
  only "clearly material" counts as material bias; "material" is reported with its interval as "past the
  bar; chance not excluded". A group's own overstatement is read as in the CRC plan. This is a stated design
  difference from the CRC study, which counted "material" comparisons.
- **Decided (2026-11-24) by the study author: B'.** The rule is written into both
  labels' sources, which the locked plan prints, and into the questions document; written 2026-11-24.

### Q11. Adjustment variables
- **Draft:** age (spline), sex, center, cigarette use, histology category, year-of-diagnosis bands.
- **Open:**
  - how to group the six smoking levels;
  - whether race belongs in the model (the CRC study described it only, and it is missing for UHN);
  - blank histology (added 2026-11-23, below): settle before the settings are locked.
- **Pipeline note (updated 2026-11-23):** merging an adjustment variable's levels under new names has been
  built since 2026-11-16 (`merge`; C3, item 6). So the smoking grouping, and option (c) for histology
  below, need settings only.
- **After earlier answers:**
  - Center has three levels (DFCI, MSK, VICC; MSK the reference), since UHN is out (Q12).
  - Histology has three levels: Adenocarcinoma (the reference), Carcinoma, and Other histologies/mixed tumor.
    Q1 = B (decided 2026-11-23) leaves squamous tumors out.
- **After Q2 = C (2026-11-23):**
  - The fifth group is one more level of the genotype term in pass 3a and in pass 3b's propensity model,
    whichever Q13 form is chosen.
  - It adds sparse cells with the Carcinoma and Other histologies/mixed tumor levels and with VICC, which
    strengthens option (c) below.
  - Pass 3b's balance verdict takes the largest standardized mean difference (SMD) across every pair of
    groups (`R/weighted.R`, `balance()`). So one mixed group of about 75-125 patients (with Q3 = C's EGFR
    variants), from young never-smokers with ROS1 or RET fusions to older patients with MET exon 14 skipping,
    makes "imperfectly balanced" on every 3b row more likely.
- **Smoking (`ca_lung_cigarette`, NSCLC data guide):** never; current; former, quit under a year; former,
  quit over a year; former, time unknown; unknown. Proposed grouping:
  - never;
  - former: quit over a year, or time unknown;
  - current: current, or quit under a year.
  - "Unknown" counts as missing, and goes to the missing-data rule (complete cases if 5% or fewer are
    missing, otherwise 20 imputations).
  - The reason for grouping a quit under a year with current: people who stop smoking in the year before a
    lung cancer diagnosis have often stopped because of symptoms, so their exposure is nearly a current
    smoker's.
- **Why smoking is in the model:** it goes with genotype (EGFR and ALK are more common in never smokers) and
  with survival through other illness, so it can confound the genotype comparison.
- **Race:** proposed as described, not adjusted, as in the CRC study. Race is not a biological variable, and
  adjusting for it in a genotype comparison could hide differences in access to care rather than explain
  anything. (It is no longer missing for a whole center, since UHN is out.)
- **Considered and left out: brain metastases at diagnosis.** The release records them (distant metastasis in
  the brain, at diagnosis, for stage IV), and they are strongly prognostic. But EGFR and ALK tumors spread to
  the brain more often, so brain metastases lie on the path from genotype to survival. Adjusting for them
  would remove part of the very effect being compared.
- **Blank histology (added 2026-11-23, after Q1 = B).** Q1 keeps patients with a blank histology in the
  population, but the model codes a blank as missing; the settings can't make a blank its own level.
  - Blank histology and smoking "Unknown" both count toward the 5% complete-case limit. About 12% of the CRC
    cohort had a blank histology; if NSCLC is similar, histology alone passes the limit.
  - Above 5%, the readiness screen blocks unless `missing_data.imputation_model` is set, and adding it after
    the lock needs a new settings version. So `imputation_model` must be settled here, before the lock.
  - Options (the study author's choice, open):
    - **(a) Keep histology and impute.** Add `missing_data.imputation_model` with engine `chained_equations`
      (the mice engine couldn't be run in the study's computing environment) and categorical method `polyreg` (multinomial). The
      settings check refuses `logreg` (logistic, two levels only), and center and histology each have three
      levels (smoking will too once Q11's grouping is written as a merge). Imputation places a blank among the three nonsquamous levels, even though a blank may be a
      squamous tumor; the plan would state this.
    - **(b) Drop histology from the adjustment.** The population is now mostly adenocarcinoma. Smoking's
      "Unknown" then becomes the only likely source of missing values, so imputation may still be needed if
      it passes 5%.
    - **(c) Merge Carcinoma and Other histologies/mixed tumor into one level,** alone or with (a). It avoids
      sparse cells where these small levels meet the ALK and KRAS groups. Settings only (`merge`).
- **Pipeline work:** none left. The settings form for merging levels (`merge`, levels grouped under new
  names) was built with the adjusted model on 2026-11-16.
- **Proposed answer:** the draft, with smoking grouped as above, race described only, and brain metastases
  left out.
- **Provisional answer (2026-11-15): the proposal.**
  - The model: age (spline), sex, center (DFCI, MSK, VICC; MSK the reference), smoking in three groups,
    histology (three levels: Adenocarcinoma, the reference; Carcinoma; Other histologies/mixed tumor; updated
    2026-11-23 for Q1 = B) and year bands.
  - Blank histology: open, options (a) to (c) above; settle before the lock.
  - Smoking: never; former (quit over a year, or time unknown); current (current, or quit under a year);
    "unknown" counts as missing.
  - Race is described only, and brain metastases at diagnosis are left out.
  - Performance status isn't in the release (the NSCLC data guide never mentions ECOG, Karnofsky or
    performance status), so the plan states it as a limitation.
  - The study author's own check: the smoking grouping, especially a recent quitter counted as current.
- **Checked 2026-11-24:**
  - The six smoking labels are spelled in the release as the merge would read them, and an unmapped value
    becomes missing.
  - In all 1,846 v2.0-public patients, histology is Unknown for 257 (14%), smoking for fewer than 11, race for 59 (3%)
    (Choudhury 2023, Table 1). Since squamous tumors leave the population and blanks stay, passing the 5%
    complete-case limit is likely; adding `missing_data.imputation_model` after the lock would need a new
    plan version.
  - The pipeline's imputation (`R/impute.R`) uses a plain multinomial model for categories, with no guard
    against sparse cells, and no made-up run has tried it with five genotype levels. (Both closed later on 2026-11-24: the logistic and multinomial draws gained mice's guard against sparse cells (its augmenting records), and a made-up whole run was imputed with five genotype levels; see the decided answer below.)
  - With imputation set, the screen still records it as a deviation, so the primary loses its "can run as
    planned" line (`screen.py`), a small fix like the coverage setting's.
- **Proposed answer (2026-11-24):**
  - Smoking: never / former / current, with a quit under a year counted as current; Unknown is missing.
  - Race and ethnicity: described only, as in the CRC plan; residual confounding by Asian ancestry is stated.
  - Histology: two levels, Adenocarcinoma (reference) and "Carcinoma or other", so the five-level genotype
    term isn't crossed with two small levels in the propensity and imputation models.
  - Add `missing_data.imputation_model` now (the CRC plan's section 9 model, the pipeline's own engine).
  - Before the lock (pipeline): record pre-specified imputation as a note, and run one made-up whole run with
    imputation and five genotype levels.
- **Decided (2026-11-24) by the study author: as proposed.** Written
  2026-11-24, with `missing_data.imputation_model` added; the two pipeline items above
  are done. The same day the pipeline's category draws (`R/impute.R`) gained a guard against sparse cells
  (mice's added pseudo-records, after White, Daniel and Royston 2010), so the gap found above is closed.

### Q13. When a group is too small
- **Draft:** under 30 patients a group is described, not compared.
  - A short EGFR or reference group stops the analysis for a decision.
  - A short ALK or KRAS group is only described.
- **What "described" means** (CRC plan, D1): the group's own survival is still reported, naive and
  corrected, so the bias within the group is still shown. Only its comparison with the reference is
  dropped.
- **After Q2 = C and Q3 = C (both decided 2026-11-23):**
  - "Other recognized driver" holds ROS1 and RET fusions, BRAF V600E, MET exon 14 skipping and ERBB2
    mutations, plus the uncommon EGFR variants (Q3). Most have their own drug, but ERBB2 mutations had none
    approved during follow-up, EGFR exon 20 insertions none for essentially all of it, and de novo T790M no
    first-line label (Q2, Q3). Their survival is mixed.
  - Its likely size is about 75-125 patients (about 55-90 without Q3's EGFR variants), from the literature,
    not BPC counts. So it would usually have 30 or more patients, and under the draft's rule it would be
    compared with the reference like the other groups. That comparison has little clinical meaning: the
    group's job is to keep the reference clean, not to be studied.
  - Under either form the group stays in pass 3b's propensity model and in its balance verdict, which takes
    the largest SMD across all pairs (Q11).
- **Pipeline fact (updated 2026-11-23):** both forms are settings only. `genotype.described_only` was built
  on 2026-11-15 (C3, item 3); `smallest_group.if_short` names only the groups that can be compared. The
  settings refuse the group if it is named in both places, or in neither. So writing Q2 into the settings
  forces an interim form (below).
- **Options:**
  - **A. `smallest_group.if_short`: "Other recognized driver: describe".** The group is compared whenever
    it has 30 or more eligible patients, which in practice means compared. The pipeline has no
    "exploratory" label: the comparison carries the ordinary materiality labels.
  - **B. `genotype.described_only: [Other recognized driver]`, with no `if_short` entry.** The group is
    always described, never compared. It keeps the group's own naive and corrected survival, and drops a
    comparison nobody would act on.
- **Checked 2026-11-23 on test copies of the settings:** on the case files with made-up calls added, A gave "compare"
  and B gave "descriptive only".
- **Proposed answer: B.** It says plainly what the group is for, and it avoids adding a labeled comparison
  that could reach "clearly material" by chance.
- **Provisional answer (2026-11-15): B.**
  - The rule: 30 patients. EGFR common and the reference block if short; ALK and KRAS mutant (one group
    since Q5 = D, 2026-11-24) are described if short.
  - "Other recognized driver" is described only, never compared, whatever its size.
  - Pipeline work: none left (`genotype.described_only`, built 2026-11-15).
  - The study author's own check: is 30 a reasonable floor, and should a short EGFR group stop the analysis?
- **Interim form, until Q13 is decided:** "Other recognized driver: describe" in `smallest_group.if_short`,
  with `described_only` left empty, both marked "TO DECIDE: question 13". It is the drafted default, so the
  provisional answer stays out of the settings.
- **Open (the study author's choice): A or B.** The proposed answer is B.
- **Checked 2026-11-24, in the code:**
  - B changes labels only. The group stays in every model and in pass 3b's balance check, and its own naive
    and corrected survival are reported.
  - Its comparison with the reference is never labeled (primary, 3a, 3b, SA2, S2, SA1, SA7 and SA13). That
    removes 13 labeled comparison rows, each of which could draw a chance "material" label (about 21-30% per
    comparison in Q5's simulation with longer delays, 9-13% with shorter ones).
  - Two wrinkles. Its comparison rows would read "not compared (smallest group)", which wrongly suggests
    fewer than 30 patients; a small fix keys that label by comparison, as the biomarker fallback already
    does. And in S2, SA1, SA7 and SA13 its own bias rows keep their labels, as a short group's do in the CRC
    plan's secondary analyses (section 8).
  - The floor of 30 comes from the CRC plan (D1) with no stated reason. It is a feasibility gate, not a guard
    against chance labels (Q8's to answer). Nothing found argues for changing it, and a higher floor would
    mainly describe ALK fusion.
- **Proposed answer (2026-11-24): B,** with the floor at 30 and a short EGFR common or reference group still
  stopping the analysis. The comparison label's wording is fixed (pipeline, small), and the plan states that
  the group's own rows keep their labels in the secondary analyses.
- **Decided (2026-11-24) by the study author: B.**
  `genotype.described_only` names Other recognized driver, `smallest_group.if_short` drops it, and the floor
  (30) and the blocking rule are decided; written 2026-11-24. The label wording is a pipeline item
  before the lock (done 2026-11-24: the comparison now reads "described, not labeled (settings)").

### Q14. The positive control
- **Draft:** Brown et al.'s NSCLC estimate (JAMA Oncol 2022;8:287-291), taken from the paper before any data
  are seen.
- **From the paper (read 2026-11-15, before any NSCLC data; full text PMC9190030):**
  - stage IV NSCLC, N=727, profiled 2015-2017;
  - median overall survival from diagnosis, unadjusted minus adjusted for delayed entry: 12.0 months (13.0
    for stage IV CRC);
  - EGFR-mutant stage IV NSCLC (N=76), from the start of first-line erlotinib or gefitinib: median 42.7
    months unadjusted (95% CI 32.3-50.3), 31.2 adjusted (25.0-44.7), a difference of 11.5 months;
  - median time from diagnosis to profiling 2.34 months (IQR 1.38-7.83);
  - entry into the risk set at genomic sequencing.
- **Still to check:**
  - which release Brown et al. used;
  - whether it included UHN;
  - whether "sequencing" means the report date or the sample date (our entry is the report date);
  - whether Brown et al.'s code filters by histology (added 2026-11-23, after Q1 = B).
- **To decide:** whether the control is the overall 12.0 months alone, or also the EGFR treatment-clock
  figure, which matches our S2.
- **Checked further (2026-11-15):**
  - The paper's text doesn't name the release, the centers, the histologies, the entry date or a minimum
    follow-up. Its supplementary code repository may; that is still to check.
  - Because the control is only descriptive, these gaps don't block it. They go in the list of known
    differences.
- **How the CRC study did it** (SAP v1.0, section 6, read only): the whole cohort's unadjusted
  naive-minus-corrected median overall survival, reported beside Brown et al.'s 13.0 months. Their cohort
  came from an earlier release, so some difference was expected. The comparison is descriptive, and no
  definition is changed to move it.
- **Known differences from Brown et al.:**
  - **Sequencing years:** the release's data guide gives 2014-2017 for DFCI, MSK and VICC. Brown et al. say
    2015-2017, as do Choudhury 2023's methods for the same three centers, so this may not be a real
    difference. The earliest report year by center is counted at the screen, in aggregate (found at Q3).
  - **Panels:** we leave out patients first sequenced on hotspot panels (Q6), while they didn't require a
    genotype.
  - **Release:** ours is v2.0-public; theirs was earlier.
  - **Entry:** ours is the sequencing report date; theirs is not stated.
  - **Histology (added 2026-11-23):** ours is nonsquamous, with blank histology kept (Q1 = B). Brown et al.
    state no histology restriction, so "all histologies" for theirs is an inference.
- **Options:**
  - **A. One control, as in the CRC study:** the whole analysis cohort's naive-minus-corrected median
    overall survival from diagnosis, beside Brown et al.'s 12.0 months. This line now differs from theirs on
    both panels (Q6) and histology (Q1), so it gives a descriptive sense of scale; a large gap from 12.0
    months is not a failed check.
  - **B. A, plus a second line:** the EGFR common group's naive-minus-corrected median in S2 (survival from
    the start of first-line treatment), beside Brown et al.'s 11.5 months (42.7 unadjusted, 31.2 adjusted).
    The definitions differ: theirs is EGFR-mutant on first-line erlotinib or gefitinib, ours is EGFR common on
    any first-line regimen. That difference is stated beside the figure.
- **Proposed answer: B.** Both lines are descriptive and cost nothing extra: S2 already estimates the EGFR
  group's naive and corrected medians, and the report places Brown et al.'s figure beside it. Neither changes
  any definition.
- **Provisional answer (2026-11-15): B,** both lines, descriptive.
  - The whole analysis cohort's naive-minus-corrected median overall survival, beside 12.0 months. Since
    Q1 = B (2026-11-23) it differs from Brown et al.'s on both panels (Q6) and histology (Q1): a descriptive
    sense of scale, and a large gap from 12.0 months is not a failed check.
  - The EGFR common group's S2 naive-minus-corrected median, beside 11.5 months. This is the closer
    comparison, since EGFR-mutant tumors are effectively nonsquamous either way (Q1). The proposed answer, B,
    is unchanged.
  - The known differences are listed beside them, and no definition is changed to move either.
  - The study author's own check: is the EGFR line close enough to show, given that first-line drugs differ
    (osimertinib became first-line standard only later)?
- **After Q2 = C (2026-11-23): unaffected.** Q2 changes the groups, not who is in the cohort, since the
  coverage rule stays EGFR, KRAS and ALK. On the made-up NSCLC-shaped files the same patients stay eligible;
  only the made-up ROS1 patient and the made-up ERBB2 S310F patients move. EGFR common is first in
  precedence and unchanged.
- **After Q3 = C (2026-11-23): unaffected.** Coverage is unchanged, so the whole-cohort line has the same
  patients, and EGFR common stays as drafted, so the S2 EGFR line is unchanged.
- **After Q4 = A (2026-11-24): unaffected.** The order never changes the whole-cohort line, and EGFR common
  stays first, so the S2 EGFR line is unchanged.
- **After Q5 = D (2026-11-24): unaffected.** The KRAS groups touch neither line.
- **Checked 2026-11-24:**
  - Brown et al.'s code repository holds only CRC code. Its commit of August 2, 2021, which changed only the CRC data
    file, is titled "Updated data to correspond to NSCLC v2.1 consortium"; with the genieBPC package's release dates,
    it points to NSCLC v2.1-consortium, not v2.0-public, an inference (C5).
  - Their CRC code enters patients at `tt_cpt_report_mos`, which a code comment calls time to the date of genomic
    sequencing; the name suggests the report date (C5). NSCLC isn't shown. Whether they included UHN, or limited
    histology, can't be checked.
  - Their 727 stage IV patients are fewer than v2.0-public's 797 de novo stage IV (Choudhury 2023). The cause
    isn't published.
  - No settings key holds a positive control (the settings refuse unknown keys). So it goes in the questions
    document, which is registered with the settings, as the CRC study's plan (section 6) carried its own.
- **Proposed answer (2026-11-24): B,** both lines, descriptive, in the questions document. The known
  differences gain three rows: the release (theirs most likely v2.1-consortium), entry (the report date in
  their CRC code; not stated for NSCLC) and cohort size (727 against 797).
- **Decided (2026-11-24) by the study author: B.** Both lines,
  descriptive, in the questions document's question 14 entry; written 2026-11-24. No setting changes.

### The coverage setting, `genotype.coverage.when_only_genes_listed` (no numbered question)
- **Draft:** "deviation": the release's panel files list genes, not codons, so a panel counts as covering
  EGFR's and KRAS's codons at gene level, stated as a deviation. The CRC study registered "accept_gene_level",
  because its plan said in advance to check at gene level when the release has no coverage file. Since Q6,
  ALK's fusion detection is settled by `fusion_panels`, so this choice governs only EGFR's and KRAS's codons.
- **Checked 2026-11-24, in the code and the GENIE 20.0 design file:**
  - Neither value changes who is assignable, and neither blocks the lock or the run. The only difference is
    in the readiness report: "accept_gene_level" writes a note; "deviation" writes a deviation, and the
    primary analysis loses its "can run as planned" line.
  - All eight capture panels tile EGFR exons 18-21 and KRAS codons 12, 13 and 61 (GENIE 20.0-public
    genomic_information.txt, rows in the panel). So a gene-level check is, for these panels, a codon-level
    one.
- **Options:** A. "accept_gene_level", with the settings' source saying in advance that coverage is checked
  at gene level, as the CRC plan did; B. "deviation", as drafted.
- **Proposed answer (2026-11-24): A.** The method is the same either way, and a deviation would mislabel a
  check the plan prescribes. The design file shows the panels cover the codons.
- **Decided (2026-11-24) by the study author: A,**
  "accept_gene_level", decided, with its source stating the gene-level check in advance; written
  2026-11-24.

---

## Part C: other open items

### C1. Drivers found outside sequencing aren't recorded (the study author's)
- **What's recorded:** the NSCLC data guide has no ALK, EGFR or ROS1 results from FISH (fluorescence in situ
  hybridization) or immunohistochemistry (IHC) (checked 2026-11-15: PD-L1 is the only biomarker on the
  pathology reports). So a patient's genotype comes only from sequencing.
- **The gap:** in 2014-2017, ALK was often tested by FISH or IHC. A fusion missed by DNA sequencing but
  found that way leaves the patient in the reference, even on a capture panel.
- **Proposed answer:** state it as a limitation. Don't define groups from treatment received, such as an ALK
  inhibitor in the regimen file: a patient has to live long enough to be treated, which is a bias of its own.
- **More evidence (checked 2026-11-15):**
  - Ali SM et al. (Oncologist 2016) found ALK fusions by hybrid-capture sequencing in tumors FISH had called
    negative. So the two tests miss different cases, in both directions.
  - The regimen file names each regimen's drugs (`regimen_drugs`, joining `drugs_drug_1` to `drugs_drug_5`).
    The adapter didn't read it then: the CRC code left `treatments.regimen` blank. (It has read it since the pipeline work of 2026-11-15; C3, item 5.)
- **EGFR drugs with uses that need no EGFR mutation (added 2026-11-23):**
  - Afatinib was approved for squamous NSCLC after platinum chemotherapy on April 15, 2016 (the LUX-Lung 8 trial;
    Drugs@FDA, NDA 201292, supplement 7, checked 2026-11-24). Q1 = B leaves squamous tumors out of the cohort, so
    afatinib in the reference is again a fair sign of a missed EGFR driver, apart from off-label use.
  - Erlotinib's maintenance and second-line indications needed no EGFR mutation until October 18, 2016, when
    the FDA limited them to exon 19 deletions or L858R (the IUNO trial; ASCO Post, November 10, 2016). That
    use applied to nonsquamous patients, so erlotinib in the reference is a weak sign of a missed driver.
  - The setting counts a drug given at any time; it can't filter by date.
- **Using treatment to measure the gap, not to regroup.** A reference patient who received an EGFR or ALK
  drug most likely had that driver, found by another test (erlotinib is the weak exception above). Counting
  such patients shows how big the gap is, and counting doesn't move anyone between groups.
  - The screen may do this: treatment receipt is not an outcome, and S2 already uses the treatment table.
  - The count is masked like every other count.
  - **"Recognized" means Q2's and Q3's lists (both decided 2026-11-23):** the four main groups' drivers, plus
    the fifth group's ROS1 and RET fusions, BRAF V600E, MET exon 14 skipping, ERBB2 mutations and the
    uncommon EGFR variants Q3 lists. Before Q2, ROS1 or BRAF drugs in the reference were expected, since
    those drivers sat there by design. Now they signal a recognized driver the first DNA test missed, found
    by FISH, IHC, RNA sequencing or another lab.
  - **Afatinib after January 2018 (Q3 = C).** The uncommon EGFR variants on Q3's list leave the
    reference, so afatinib in the reference signals a missed EGFR driver, or a variant outside that list (Q3
    states what C leaves there).
- **Options:**
  - **A. A limitation only.**
  - **B. A, plus a note in the readiness screen:** how many reference patients received a drug aimed at a
    listed or recognized driver.
    - Pipeline work: the adapter reads `regimen_drugs`; a settings choice lists the drugs aimed at each driver,
      with the FDA labels as source (crizotinib serves ALK, ROS1 and MET, so the note counts drugs, not
      drivers); the screen adds the note; tests.
    - If the note shows many, the study author decides before the lock, as a deviation.
  - **C. Move or leave out reference patients by the treatment they received.** Not recommended: a patient
    must survive long enough to be treated, so this builds in a bias of its own.
- **Proposed answer: B.**
- **Provisional answer (2026-11-15): B.**
  - The limitation is stated in the plan.
  - The readiness screen notes, masked, how many reference patients received a drug aimed at a listed or
    recognized driver. No one is regrouped.
  - Pipeline work:
    - the adapter reads `regimen_drugs`;
    - a settings choice lists each driver's drugs, sourced to the FDA labels;
    - the screen adds the note;
    - tests.
  - The study author's own check: is a targeted drug in the reference a fair sign of a missed driver, and
    which drugs belong on each list?
- **Open (the study author's choice, added 2026-11-23):** keep erlotinib on the EGFR list and state that it
  is a weak sign before October 18, 2016, or remove it from the list.
- **Open (the study author's choice, added 2026-11-23, after Q2 = C): which fifth-group drugs to count.**
  - On the release's drug list (data guide, Appendix 2): crizotinib, entrectinib, dabrafenib, trametinib,
    vemurafenib, cabozantinib, the trastuzumab drugs and neratinib.
  - Not on it: capmatinib, tepotinib, selpercatinib, pralsetinib, larotrectinib and trastuzumab deruxtecan.
  - Suggested:
    - keep the ROS1 and BRAF rows, and consider adding vemurafenib to BRAF;
    - drop the NTRK row: NTRK stays in the reference by design, so an NTRK count would measure fusions the
      panel found, not missed drivers (entrectinib is counted under ROS1 anyway);
    - add no MET row: its only drugs on the release's list (crizotinib; cabozantinib, off label) also serve
      other drivers;
    - RET (cabozantinib, off label) and ERBB2 (the trastuzumab drugs) are weak signs; trastuzumab is also
      given for ERBB2 amplification, which stays in the reference.
  - Keep rows few: if two counts differ by fewer than 11, every count is shown as a range.
- **Checked 2026-11-24:**
  - The screen matches a drug's base name as a whole word, ignoring case, so "Erlotinib" finds "Erlotinib
    Hydrochloride". It prints each row's label before its drug list, so labels should be short.
  - The release guide's drug list (its August 2022 version) names icotinib, rociletinib and ensartinib, and
    not dacomitinib, capmatinib, tepotinib, selpercatinib, pralsetinib, larotrectinib, sotorasib or
    adagrasib. An earlier guide's longer master list does include some of these, so the check after download
    is the real test.
  - Erlotinib's maintenance and second-line use needed no EGFR mutation until October 18, 2016, so it is a
    weak sign before then. Crizotinib, ceritinib and lorlatinib treat both ALK and ROS1, and crizotinib MET.
  - Other approval dates (crizotinib for ROS1, dabrafenib with trametinib, entrectinib) were confirmed from the FDA
    approval letters (C4, 2026-11-24).
- **Proposed answer (2026-11-24): four rows.** "EGFR": gefitinib, afatinib, osimertinib, icotinib,
  rociletinib. "EGFR (erlotinib)": erlotinib alone, with the weak-sign wording in the source. "ALK or ROS1":
  crizotinib, ceritinib, alectinib, brigatinib, lorlatinib, ensartinib, entrectinib. "BRAF V600E":
  dabrafenib, trametinib, vemurafenib. No MET, RET, ERBB2, KRAS or NTRK row: their drugs are absent, shared,
  or treat what the reference keeps by design. The count is a lower bound (trial drugs masked; FISH, IHC and
  RNA not recorded).
- **Decided (2026-11-24) by the study author: four rows.** Written
  2026-11-24. After download the regimen file is also searched for the eight drugs the guide's list lacks
  (when the download is checked).

### C2. Choices carried from the CRC plan (the study author's)
These are statistical choices, confirmed in the dry run. Proposed: keep each, except as noted.

| Choice | Draft | Note |
|---|---|---|
| `adjustment.year_bands` | 2013 or earlier; 2014-2015; 2016-2017 | Proposed: make the last band "2016 or later" (`from: 2016` only), so no diagnosis year falls outside every band |
| SA1 `within_months` | 6 | Keep. Brown et al. report a median of 2.34 months from diagnosis to profiling in stage IV NSCLC (IQR 1.38-7.83), so a 6-month cut leaves out more than a quarter: it does narrow |
| `ph_check.split_months` | 12 | Keep. The reference is now "No recognized driver" in a nonsquamous population (Q1 = B, Q2 = C), with a likely median of roughly 9-12 months, below Ellis et al.'s unselected nonsquamous baseline of about 13, so 12 still fits |
| `survival_after_entry` (D2) | 730 days, 11 deaths, move entry by the window | Keep. D2 asks whether the release's "two years of possible follow-up" was really a rule to survive two years. If fewer than 11 patients died within 730 days of their report, entry moves to report + 730 days. In stage IV NSCLC many such deaths are expected, so entry should stay at the report |
| `stability.risk_set` (the t* rule) | 20 | Keep. A group's corrected curve is trusted from the first day 20 or more of its patients are at risk. Deaths before that day make the conditional contrast co-primary for the group (CRC SAP, section 6) |
| `summary.survival_at_years`, `median_limit_years` | 1-5 years; 5 | Keep. Later years rest on fewer patients, which their intervals show (the stability rule governs a curve's start, not its later years) |
| `uncertainty` | 1000 resamples, 95%, seed 20261113 | Keep |
| `missing_data` | complete case up to 5% missing, else 20 imputations | Keep. With smoking's "unknown" counted as missing (Q11), imputation may well be used. Blank histology, which Q1 = B keeps in the population, also counts as missing in the adjusted and weighted models. If about 12% are blank, as in CRC, and histology stays in the model, imputation is near certain, so `missing_data.imputation_model` has to be settled at Q11 (options a to c) before the lock (set at Q11, decided 2026-11-24) |
| `weighting` | as the adjustment, trim at 1 and 99, standardized mean difference (SMD) target 0.1 | Keep. The squamous-share imbalance Q1 expected under its option A is gone, but the small Carcinoma and Other histologies/mixed tumor levels may be imbalanced in the ALK and KRAS groups (Q11, option c). The fifth group (Q2) enters the balance verdict even if it is only described (Q11, Q13) |
| `assumption_check.estimators` | MB, IPW1, IPW2 | Keep (all three set in advance) |
| `privacy.min_count` | 11 | Keep (the GENIE terms) |

**Provisional answers (2026-11-15): all as proposed.** Every choice stays as drafted, except the last year
band, which becomes "2016 or later" (`from: 2016`).

**Checked 2026-11-24, with the choices never put as questions:**
- Every C2 choice holds except the year bands. The release gives no diagnosis year, so the adapter estimates it
  from the birth year and age, off by one year either way for about a quarter of patients. A 2017 diagnosis can
  then be coded 2018 and fall in no band, counting as missing. An open last band ("2016 or later") closes the
  gap (on made-up years, about 12% of 2017 diagnoses fell in no band under the draft, none under the change).
- The other choices never put as questions (the study's name, the source, the cohort's stage IV, age and
  structural rules, the entry rules, `genotype.results_from` and `variant_text`, the coverage rule,
  `time.days_per_year`, `adjustment.band_min_patients`, `ph_check.p_threshold`,
  `uncertainty.when_a_resample_has_no_value` and the analyses list) are confirmed as drafted, each with a fuller
  source. `study.cancer` should name the three centers, since no UHN patient is assignable (Q6).
- Limitations to state: the estimated year puts about 1 in 8 diagnoses in an edge year into the neighboring
  band; and, if the release's exclusion of patients over 89 "at any time point" is applied as written, old
  patients who lived past 89 are missing, a small selection on survival.
- `study.registered_plan` is left for the registration: the file is registered exactly as
  it will be locked, so it can say where the link will be recorded (the provenance log), not the link itself.

**Proposed answer (2026-11-24): confirm every C2 and never-asked choice as drafted,** except the open last year
band and the fuller `study.cancer`, and mark each decided. Only `study.registered_plan` then stays pending.

**Decided (2026-11-24) by the study author, as proposed.** Written 2026-11-24: every choice but
`study.registered_plan` marked decided, a test that only it stays pending, and both limitations added to the
study's stated limitations.
(Later on 2026-11-24 `study.registered_plan` was decided too: its text says the registration's link is in the
provenance log.)

### C3. Process
- **How the settings name who decided (updated 2026-11-23).** There is no clinical review (dropped
  2026-11-20), so every decided choice's `made_by` is "NSCLC study author". The settings are registered
  publicly, so that is public too.
- **Registering on the Open Science Framework (OSF) before the download:** proposed yes, as the CRC study did.
  - Make it a new registration of its own; the CRC registration (osf.io/eyq6b) stays as it is.
  - Register the decided settings file exactly as it will be locked, plus the questions document
    ([nsclc_settings_review.md](nsclc_settings_review.md)), stating that there was no clinical review.
  - The registered settings carry the nonsquamous population (Q1 = B), and the registration states that the
    all-histology view is not reported, and why (Q1).
  - It also states the reference's definition (Q2): "No recognized driver" means no recognized driver found
    by the first panel's DNA sequencing, with NTRK kept in it and the detection limits given driver by
    driver. And it states that the mixed reference view (the draft's "No listed driver") is not reported,
    since SA4 is deleted.
  - Not this dry run: it mixes provisional answers with decided ones, and the registered settings already
    carry the decisions.
  - The OSF link goes in the provenance log, not in the settings, so the registered file and the locked file
    stay the same file.
- **Where the answers go (updated 2026-11-24):** a decided answer goes into the settings with `made_by` "NSCLC
  study author": every question's (Q12 following Q6; Q14 has no setting), C1's, the fusion rows', the coverage
  setting's, and C2's with the choices never put as questions. Only `study.registered_plan` keeps "draft,
  decision pending", until the registration. (Later on 2026-11-24 it was decided too, its text pointing to the provenance log for the link, so no choice keeps "draft, decision pending".)
  - **Q2 (C, decided 2026-11-23), written 2026-11-23:**
    - `genotype.reference` ("No recognized driver") becomes decided, with `made_by` "NSCLC study author";
      `tests/test_settings.py`'s check of the decided set changes with it.
    - `genotype.groups` and `analyses` stay "draft, decision pending" (Q3, Q4 and Q5 are decided, below;
      the groups wait on the fusion rows and the MET and ERBB2 scope, and `analyses` on choices still
      provisional, such as SA1's 6 months in C2). Their source and note record Q2 and SA4's deletion. (Both were decided on 2026-11-24: the groups with the fusion rows and the MET and ERBB2 scope, `analyses` with C2.)
    - One of `smallest_group.if_short` and `genotype.described_only` must name the fifth group, as an
      interim form pending Q13. (Q13 = B, decided 2026-11-24: `genotype.described_only` names it, and `if_short` no longer does.)
    - `coverage.required`'s note records that the rule stays EGFR, KRAS and ALK.
  - **Q3 (C, decided 2026-11-23), written 2026-11-23:**
    - the three EGFR rules join "Other recognized driver" after Q2's seven (the last section);
    - `genotype.groups` stays "draft, decision pending" (as under Q2 above). Its source and note record Q3,
      citing Lindeman 2013, Table 12, for the EGFR rules (C4);
    - `coverage.required` is unchanged. Its note's "TO DECIDE: follows question 3" is answered: every capture
      panel covers EGFR exons 18-21, and the panel files list genes only, so adding C's codons would change no
      one;
    - `reference_drugs`' note adds that afatinib in the reference after January 12, 2018 signals a missed EGFR
      driver or an EGFR change the rules don't list (C1);
    - the analyses' source still leaves SA3 out, and adds that an EGFR common tumor with one of C's calls, most
      often T790M, stays EGFR common by precedence (Q4).
  - **Q4 (A, decided 2026-11-24), written 2026-11-24:**
    - the order is unchanged, so no group's rules change;
    - `genotype.groups` stays "draft, decision pending" (as under Q2 above). Its source records Q4 and its
      reasons, and its note the limitations and the trigger;
    - the analyses' source gives SA3's reason as Q4 states it, and their note records that SA3 stays out;
    - the note check in `tests/test_q3_egfr_rules.py` looks for "TO DECIDE: question 5" instead of
      "questions 4-5".
  - **Q5 (D with K, decided 2026-11-24), written 2026-11-24:**
    - `genotype.groups`: one KRAS mutant group (two rules, no except entry); its source records Q5 and
      rewrites Q4's KRAS text; its note gets the RAS changes left in the reference, the KRAS transcript and a
      TO DECIDE line naming the fusion rows;
    - `smallest_group.if_short`: "KRAS mutant: describe" in place of the two KRAS keys;
    - `analyses`: SA13 added, with its reason in the source and a line in the note; SA3's reason gives 3 of
      3,625 patients in public MSK and TCGA data (not GENIE);
    - `genotype.reference`'s source (decided) says "the other groups' drivers", not "the five groups'";
    - tests: `tests/test_q5_kras.py` (30), `tests/test_q4_precedence.py` rewritten (36), and the Q3
      note check looks for "TO DECIDE: which ALK" instead.
- **When to do the pipeline work the dry run found:** before the decisions.
  - Each piece is a general feature that any study could use, so a different decision would change only the
    settings' values, not the code.
  - Building first keeps the lock, and so the download, from waiting on code.
  - Grouping levels (item 6) came with the adjusted model in phase 2.
- **Pipeline work found in the dry run:**
  1. The fusion reader: `data_fusions.txt` into the results table as kind `fusion`, with the download
     check's fusion-gene label checks. Needed whatever the answers.
  2. A setting naming, for each fusion gene, the panels that detect its fusions, read by the coverage check
     instead of the gene list (Q6).
  3. A setting marking a group as described only, never compared (Q13).
  4. The site-code download check runs only when an analysis reads `other_primary_same_cancer`; otherwise it
     is skipped, with the reason (Q9).
  5. The adapter reads `regimen_drugs`. A setting lists each driver's drugs, and the screen notes, masked,
     how many reference patients received one (C1).
  6. In phase 2: merging an adjustment variable's levels under new names (Q11). Built 2026-11-16 (`merge`).
- **Open (the study author's choice, found at Q2, 2026-11-23): how to catch a different MET numbering.** Decided 2026-11-24 (C5): both. The guard stays and the label check is now gene-aware; a per-rule count and a transcript check were built; the MET transcript was settled from GENIE's pipeline.
  - (a) Build a download check that each group rule matches at least one call, shown only as present or
    absent. This is new pipeline work.
  - (b) Keep the cheaper p.X1010_splice guard rule, which is in the rules as written (Q2): the download
    check FAILs if no call is written that way. Nothing is built.
  - A present-or-absent check alone wouldn't notice a shift on the MET splice rule, since p.X981_splice
    still falls inside 963-1010 (Q2). Listing the codons each rule matched, positions only, would.
  - Either way, confirm before the lock that the release numbers MET on NM_000245. Genome Nexus's canonical
    MET transcript is ENST00000397752, which is NM_000245 (1,390 amino acids).
- **Open (found at Q3, 2026-11-23): four general checks before the lock.** Built 2026-11-24, except the optional EGFR-only check, which was not built: the per-rule count, the transcript check and the gene-aware label check (C5) cover the EGFR rules.
  - Accept only [low, high] codon ranges in the settings check: a reversed range now silently drops calls,
    and a three-number range crashes the screen.
  - Trim gene and class in matching, as the download check does.
  - Count at the screen, in driver genes, nonstandard class spellings (In_Frame_DEL, Frame_Shift_DEL) and
    blank or codon-less labels.
  - Optionally, an EGFR-only download check of the transcript and reference letters (new code in
    `check_download.py`); the existing label guards ignore the gene (p.L858R in any gene satisfies EGFR
    common's check). The per-rule match check, option (a) above, would cover the EGFR rules too.
- **Pipeline work before the lock, for Q3 = C (decided 2026-11-23):** Done 2026-11-24, with tests; the transcripts were settled at C5.
  - In the screen's overlapping-groups note, report EGFR common tumors that also carry one of C's calls
    apart from the other overlaps (Q3, Q4). Mask each part on its own, and split the run's overlapping-groups
    count the same way. Add tests: none covers the note or the count now. The split compares gene names, so
    the trimming check above comes first.
  - Count EGFR fusion rows by their fusion text at the screen (Q3).
  - Confirm that the release numbers EGFR on ENST00000275493 / NM_005228, and ERBB2 on NM_004448. In the
    CRC release, ERBB2 rows carry ENST00000269571, with the RefSeq column blank (Q2).
  - Tests for the three EGFR rules: written with them (`tests/test_q3_egfr_rules.py`, 71 tests).
- **Pipeline work before the lock, for Q4 = A (decided 2026-11-24):** Built 2026-11-24, with tests: the screen and the run's descriptive counts split this way.
  - Widen the overlap-note split above into two parts: same-gene overlaps only (EGFR common with a Q3 EGFR
    call; KRAS G12C with KRAS other), and cross-gene ones (two matched groups whose calls are in different
    genes; a tumor with both kinds counts here). Mask each part on its own, and show the total only when
    neither part is masked. Then no part can be worked out from the total and the other, and the cross-gene
    part, which Q4's trigger reads, is never hidden to protect the other. The run's present rule for
    descriptive counts keeps the total and, when one part is small, hides the other part too (a same-gene part
    of 1-10 would hide the cross-gene part), so the run needs this rule, and so does the screen, which has no
    subtraction check of its own.
  - Optionally, a part of its own for KRAS G12C tumors with another KRAS call, since the same-gene part mixes
    them with the far larger EGFR part (Q4).
  - Tests on made-up tumors for each pair of main groups (EGFR common with ALK, EGFR common with each KRAS
    group, ALK with each KRAS group, KRAS G12C with KRAS other): written with the decision
    (`tests/test_q4_precedence.py`, 38 tests). Swapping ALK fusion before EGFR common, or KRAS other
    before KRAS G12C, makes them fail.
  - The note check in `tests/test_q3_egfr_rules.py`, which looked for "questions 4-5": changed with the
    decision. Under A the test that pins the order (`tests/test_q2_fifth_group.py`) is unchanged.
  - SA3's reason, as Q4 states it (after Q3 = C): written into the analyses' source with the decision.
  - Since Q5 = D (2026-11-24) there is one KRAS group: the KRAS same-gene part and the optional KRAS part above
    go, and the pair tests are rewritten for one KRAS group.
- **Pipeline faults found at Q5 (2026-11-24), on made-up files, under every option:** a whole run on the
  tests' made-up NSCLC-shaped files stops before the reports.
  - SA6's R step (the quasi-independence check) stops with "invalid xmin" from tranSurv when a group is tiny
    (the made-up ALK group: 3 patients, 1 death).
  - With that group raised to 18, the report step stops (`reports.py`, "boolean value of NA is
    ambiguous") on an SA6 IPW row whose standard error is missing.
  - The existing whole-run test uses the CRC fixture, so no test covers an NSCLC-shaped run. Both faults need
    fixing, with a test, before the NSCLC run; a small real group could meet either one. Both were fixed 2026-11-24, with tests.
- **Q1 = B needs settings only (added 2026-11-23).** It also closes Q1's unchecked-label trap for histology.
  - The new rule is written as "in", so the download check (`searched_labels` in `check_download.py`) checks
    all three labels in the cancer file. SA7 and the adjustment levels use the same strings.
  - This check FAILs, rather than flagging for review, if a label is absent from the cancer file, and
    the step that checks the download allows no FAIL. That is very unlikely with about 2,000 patients
    and labels taken from the release's own coded list, but it is a new way the download check can stop.
  - On the made-up NSCLC-shaped test files, the check passes with the three labels.
- **Q2 = C needs settings only (added 2026-11-23).** It adds new download-check routes:
  - FAIL if absent: the genes the new rules name (BRAF, MET and ERBB2), and the exact labels p.V600E and
    p.X1010_splice.
  - REVIEW if absent: the Splice_Site class, and ROS1 and RET as fusion genes.
  - A gain: the ROS1 and RET labels move from SA4's unchecked `if_result` into checked group rules.
  - On the unchanged made-up NSCLC-shaped files: FAIL on MET, p.V600E and p.X1010_splice; REVIEW on RET and
    Splice_Site. With made-up calls added, no FAIL.
  - The step that checks the download allows no FAIL, so these are new ways the download check can stop after the lock.
- **Provisional answers (2026-11-15; updated 2026-11-23 after clinical review was dropped): all as proposed.**
  - Decided choices carry `made_by` "NSCLC study author"; there is no reviewer to name.
  - A new OSF registration, before download, of the decided settings and the questions document (not this
    dry run), stating that there was no clinical review.
  - The OSF link goes in the provenance log.
  - Pipeline work items 1-5 were built on 2026-11-15; item 6 came with phase 2, on 2026-11-16.
  - Carried out: the settings file and the questions document were registered on OSF before any NSCLC
    clinical or genomic file was downloaded; the provenance log gives the link and the date.

### C4. Citations to check

Checked 2026-11-15 against primary sources where they could be reached: the paper on PubMed, PMC or Europe
PMC; the FDA reviewers' approval summaries; NCBI RefSeq. "Secondary" marks a figure taken from a summary.

**Confirmed**

| Source | Used for | What was confirmed |
|---|---|---|
| AACR Project GENIE 13.0-public data guide, assay descriptions | Q6 | which panels call structural variants |
| GENIE BPC NSCLC v2.0-public Analytic Data Guide v5 | Q10, Q12, C1 | the sections cited |
| Cheng DT et al., J Mol Diagn 2015;17:251-264 | Q6 | 33 introns across 13 genes, plus the TERT promoter; EML4-ALK |
| Frampton GM et al., Nat Biotechnol 2013;31(11):1023-1031 (FoundationOne) | Q6 | 47 introns of 19 genes frequently rearranged in cancer |
| Ali SM et al., Oncologist 2016;21:762-770 | Q6 | hybrid capture of ALK intron 19 |
| Benayed R et al., Clin Cancer Res 2019;25:4712-4722 (MSK) | Q2, Q6 | ALK introns 18 and 19 tiled; RNA sequencing found fusions DNA testing missed, a driver in about 14-15% of tumors DNA had called driver-negative; same-era frequencies (Q2) |
| Choudhury NJ et al., Clin Cancer Res 2023;29:3418-3428 (the BPC NSCLC cohort paper) | Q1, Q2, Q6, Q10 | Table 1 (171 of 1,846 squamous), Supplemental Table 1 (samples by panel), the three-part split it reports (44% targetable, 18% KRAS other than G12C, 38% no druggable target) and the later-line checkpoint figures (175 of 289 on nivolumab). Only the reported split is cited, not the knowledge-base definition behind its "targetable" |
| Lindeman NI et al., J Thorac Oncol 2013;8(7):823-859 (the 2013 guideline) | Q1, the cohort rule, Q3 | the source of the "adenocarcinoma component" wording (Recommendation 1.2; see Q1), and now the source for the nonsquamous cohort rule (`cohort.rules`). For Q3 (2026-11-23, author manuscript): Table 12, the EGFR mutations at 1% or more of EGFR mutations, and its footnote; Recommendation 6.5 (copy number not used to choose EGFR drugs) |
| FDA approval of pembrolizumab with PD-L1 IHC 22C3, October 2, 2015 | Q10 | the date (AACR, Merck announcements) |
| FDA first-line approval of pembrolizumab, PD-L1 50% or more: October 24, 2016 (Pai-Scherf L et al., Oncologist 2017;22(11):1392-1399) | Q10 | the date |
| KEYNOTE-024, Reck M et al., N Engl J Med 2016;375:1823-1833 | Q10 | the citation |
| KEYNOTE-042, Mok TSK et al., Lancet 2019;393:1819-1830 | Q10 | the citation |
| FLAURA, Soria JC et al., N Engl J Med 2018;378(2):113-125 | Q2 | progression-free survival 18.9 versus 10.2 months |
| FLAURA overall survival, Ramalingam SS et al., N Engl J Med 2020;382(1):41-50 | Q7 | median 38.6 versus 31.8 months; add it to the settings' source |
| ALEX, Peters S et al., N Engl J Med 2017;377(9):829-838 | Q2, Q7 | the citation |
| ALEX overall survival, Mok T et al., Ann Oncol 2020;31(8):1056-1064 | Q7 | 5-year 62.5% versus 45.5% |
| CodeBreaK 100, Skoulidis F et al., N Engl J Med 2021;384(25):2371-2381 | Q2, Q5 | the citation |
| FDA accelerated approval of sotorasib, May 28, 2021 | Q5 | the date (FDA announcement) |
| FDA approvals for ROS1: crizotinib March 11, 2016; entrectinib August 15, 2019 | Q2 | the dates (Drugs@FDA) |
| FDA approval of dabrafenib with trametinib for BRAF V600E NSCLC: June 22, 2017 (Odogwu L et al., Oncologist 2018;23:740-745) | Q2 | the date |
| FDA approvals for the fifth group's other drivers and NTRK (Drugs@FDA): capmatinib May 6, 2020 and tepotinib February 3, 2021 (MET exon 14 skipping); selpercatinib May 8, 2020 and pralsetinib September 4, 2020 (RET); trastuzumab deruxtecan August 11, 2022 (ERBB2 mutations); larotrectinib November 26, 2018 (NTRK) | Q2, C1 | the dates (2026-11-23) |
| FDA approval widening afatinib's first-line use to non-resistant EGFR mutations: January 12, 2018 (NDA 201292, supplement 14; the indication names no variants, and section 14.1 reports 32 patients with G719X, L861Q or S768I, 3 of them with a common variant too; T790M appears only in a mouse-model sentence in 12.1) | Q3, C1 | the date (Drugs@FDA) and the label text |
| Other EGFR drug labels (Drugs@FDA): osimertinib November 13, 2015 (T790M after an EGFR drug) and April 18, 2018 (first-line, exon 19 deletions and L858R only); amivantamab May 21, 2021 (exon 20 insertions) and March 1, 2024 (first-line); mobocertinib September 15, 2021, approval withdrawn July 15, 2024 (Federal Register 89:57418); erlotinib (2013 and 2016 labels) and gefitinib (2015) first-line for exon 19 deletions and L858R only | Q3 | the dates and indications (2026-11-23) |
| EGFR's transcript in Genome Nexus's public isoform lists (MSK and UniProt): both give ENST00000275493 / NM_005228.3 (GENIE's own copy unread; either list gives the same EGFR transcript) | Q3 | the transcript, and in the CRC release all 55 EGFR rows on it (2026-11-23) |
| Reita D et al., Cancers (Basel) 2021;13(19):4926 | Q3 | a paper giving exon 18 as codons 688-728, exon 19 as 729-761 and exon 20 as 762-823 |
| Read in full (Europe PMC or PMC): Jordan EJ et al., Cancer Discov 2017, and Singal G et al., JAMA 2019 | Q3, Q4 | how each grouped EGFR (2026-11-23); for Q4, how each handled two drivers: Singal per gene, Jordan by a ranking this study doesn't use (2026-11-24). Jordan's per-variant counts are ambiguous in the PMC text, so only its grouping is used. He M 2012, Arcila ME 2013, Yasuda H 2013, Gallant JN 2015 and Robichaux JP 2021 were also read in full, for the variant checks behind Q3's rules |
| Yang JC-H et al., Lancet Oncol 2015;16(7):830-838 (afatinib, uncommon EGFR, LUX-Lung 2, 3 and 6) | Q3 | the citation |
| EGFR exon 19 on NCBI RefSeq NM_005228.5 | Q3 | exon 19 is c.2185-c.2283, codons 729-761 exactly, with no split codon (exon 18: 688-728; exon 20: 762-823; exon 21: 824-875) |
| MET exon 14 and ERBB2 exon 20 on the NCBI RefSeq exon models (UCSC hg19), NM_000245 and NM_004448 | Q2 | MET exon 14 is c.2888-c.3028, codons 963-1010, with codon 1010's first base exon 14's last; ERBB2 exon 20 is c.2308-c.2493, codons 770-831; the reference codons give the MET and ERBB2 except lists (2026-11-23) |
| Kris MG et al., JAMA 2014;311(19):1998-2006 (read in full, supplement included) | Q4 | 24 of 733 fully tested tumors had drivers in two genes, 20 of them with PIK3CA or MET amplification; supplement eTable 5's 27 two-gene tumors (all 1,007 tested) include 2 pairing two of this study's main groups, both EGFR with ALK (2026-11-24) |
| Gainor JF et al., Clin Cancer Res 2013;19:4273-4281 (read in full) | Q4 | 1 of 1,687 specimens (1,683 patients) with two of EGFR, KRAS and ALK; 0 of 75 ALK tumors with EGFR or KRAS (2026-11-24) |
| Lo Russo G et al., Oncotarget 2017;8(35):59889-59900 (read in full) | Q4 | pooled EGFR-with-ALK case reports: responses 51% of 39 lines on ALK drugs, 43% of 53 on EGFR drugs; EGFR drug first in 22 of 23 given both (2026-11-24) |
| Choudhury NJ et al., Clin Cancer Res 2023;29:3418-3428 (the BPC NSCLC cohort paper, as above; read in full) | Q4 | an EML4-ALK fusion acquired on erlotinib, then ALK G1202R on crizotinib; the earliest sequencing report used for survival (2026-11-24) |
| Zhuang X et al., Cancer Med 2019;8(6):2858-2866 (read in full) | Q4 | in 3,774 Chinese patients, KRAS showed no clear effect on the EGFR drug's benefit, in small numbers (2026-11-24) |
| FDA labels (Drugs@FDA): crizotinib (ALK 2011, ROS1 2016), erlotinib, afatinib, gefitinib, osimertinib, alectinib, dabrafenib with trametinib | Q4 | the dates in Q4 (2026-11-24); sotorasib's date is the FDA announcement already cited for Q5 |
| Public cBioPortal counts (lung_msk_2017, luad_mskcc_2023_met_organotropism, msk_impact_2017, luad_tcga_pan_can_atlas_2018), grouped by the pipeline's own code and recounted separately | Q4, Q5 | the pair counts in Q4; Q5's KRAS shares and the RAS changes left in the reference; counts only, no patient rows kept (2026-11-24) |
| The local CRC v2.0-public mutation file (counts only) | Q4, Q5 | both forms of two-letter changes occur, from all three centers; all 684 KRAS records are numbered on NM_033360, and the 597 with a protein change at codons 12, 13 and 61 are clean Missense_Mutation calls (Q5) (2026-11-24) |
| Brown S et al., JAMA Oncol 2022;8(2):287-291 | Q1, Q5, Q14, C2 | the figures recorded in Q14; no KRAS group in NSCLC (Q5, 2026-11-24) |
| Arbour KC et al., Clin Cancer Res 2021;27:2209-2215 (read in full) | Q5 | MSK, sequenced 2014-2018, risk set from the sequencing date: median overall survival 13.4 months for G12C against 13.1 for other KRAS (p=0.96); never-smokers 1% against 10%; tumor mutational burden 8.8 against 7.0; PD-L1 50% or higher 36% against 27%; checkpoint-inhibitor response 26% against 28% (2026-11-24) |
| Wankhede D et al., Diagnostics (Basel) 2023;13:3043 (read in full) | Q5 | G12C against other KRAS, overall survival hazard ratio 1.03 (0.84-1.26); advanced disease 0.92; nonsquamous-only studies 1.06 (2026-11-24) |
| El Osta B et al., J Thorac Oncol 2019;14:876-889; Yu HA et al., J Thorac Oncol 2015;10:431-437 (both read in full) | Q5 | no overall survival difference between G12C and other KRAS in metastatic disease, in LCMC and at MSK; Yu's shorter survival with codon 13 at MSK (HR 1.52) did not hold in 682 patients elsewhere (2026-11-24) |
| Lee JK et al., NPJ Precis Oncol 2022;6:91 (full text searched) | Q5 | Flatiron Health and Foundation Medicine data: median survival G12C 11 months, G12V 10, G12D 12 (2026-11-24) |
| Kehl KL et al., JAMA Netw Open 2021;4:e2117547 (Methods read) | Q3, Q5, Q7, C1 | the consortium's 2021 analysis followed NSCLC patients through August 31, 2020 (2026-11-24) |
| Drugs@FDA (openFDA): sotorasib NDA 214665, adagrasib NDA 216340; ClinicalTrials.gov NCT03600883 (CodeBreaK 100) and NCT03785249 (KRYSTAL-1) | Q5 | approvals May 28, 2021 and December 12, 2022, both after at least one prior therapy; trial starts August 27, 2018 and January 15, 2019 (2026-11-24) |
| Choudhury NJ et al., Clin Cancer Res 2023;29:3418-3428 (as above) | Q5 | its 13% G12C and 18% "KRAS non-G12C" are shares of all 1,846 patients, with a wider driver definition; its survival analysis (Figure 3A) uses one KRAS group (2026-11-24) |

**Also confirmed 2026-11-24** (the dry run's C5; each read as stated):
- Lindeman NI et al. 2018, read in full in its co-publication, Arch Pathol Lab Med 2018;142:321-346 (Q2, Q3, Q5): the
  findings in C5. ROS1 for every patient with advanced lung adenocarcinoma (statement 1); BRAF, RET, ERBB2 and MET in
  larger panels (expert consensus); NTRK and NRAS only among emerging markers, with no statement; the 2013 EGFR table
  not reprinted, but its 1% statement reaffirmed (its methods supplement, Table 4b), so the EGFR rules cite Lindeman
  2013, Table 12.
- The twelve fifth-group papers read in full (Q2): Shaw 2014; Drilon 2020 (N Engl J Med); Planchard 2016; Paik 2015;
  Drilon 2020 (Nat Med); Arcila 2012; Greulich 2012; Pahuja 2018; Bose 2013 (which doesn't support L755); Robichaux
  2019; Li 2018; Li 2022 with its supplement.
- Yu HA et al., Ann Oncol 2014;25:423-428 (PMC3905781, read in full; Q3): all 20 tumors with T790M before any EGFR
  drug also had L858R or an exon 19 deletion.
- Yang JC-H et al., Lancet Oncol 2015;16:141-151 (LUX-Lung 3 and 6 overall survival; Q3): the four figures Q3 quotes
  are in the published abstract, as afatinib-arm medians (exon 19 deletions 33.3 and 31.4 months, L858R 27.6 and
  19.6).
- Read in full (Q5): Ruppert AM et al., JTO Clin Res Rep 2020 (no survival difference by KRAS subtype, 2012-2013);
  Noordhof AL et al., JTO Clin Res Rep 2023 (G12C against other KRAS on first-line immunotherapy, alone or with
  chemotherapy: no significant difference); Smith G et al., Br J Cancer 2010, Janakiraman M et al., Cancer Res 2010,
  and Poulin EJ et al., Cancer Discov 2019 (KRAS K117N, A146T and L19F active in the lab; A59 not tested); Kehl KL et
  al., JCO Precis Oncol 2024 (one KRAS group, and EGFR mutations or structural variants as one group); and Singal
  2019's KRAS grouping (one group).
- de Bruijn I et al., Cancer Res 2023;83:3861-3867 (read in full) and GENIE's code on GitHub (the transcripts, C5): GENIE annotates
  mutations with Genome Nexus, set to its UniProt transcript list in every version since 2020.
- The FDA approval letters (Drugs@FDA; Q1, Q2, C1): erlotinib, NDA 021743, supplement 25 (October 18, 2016); afatinib
  for squamous NSCLC, NDA 201292, supplement 7 (April 15, 2016); crizotinib for ROS1, NDA 202570, supplement 16;
  dabrafenib with trametinib, NDA 202806, supplement 6; entrectinib, NDA 212725.
- Davies KD et al., Clin Cancer Res 2012; Kohno T et al., Nat Med 2012; Lipson D et al., Nat Med 2012; Benayed 2019
  (all read in full; ROS1 and RET detection, C5): where ROS1 and RET break (ROS1 mostly in intron 31, and in introns 33 and 34 from
  Benayed; RET mostly in intron 11, sometimes 10 or 7).
- Das R et al., Cancers (Basel) 2022;14:4814 (read in full; Q2): MET exon 14 skipping with c.3028+3A>T, a change near
  the splice site but not at it.

**Not settled** (optional by hand since 2026-11-24: none changes a registered figure; C5)

| Source | Used for | What's missing |
|---|---|---|
| DFCI OncoPanel v3 (SETTLED 2026-11-23, see Q6) | Q6 | The BWH "ONCOPANEL (POPv3) TEST INFORMATION" sheet (Internet Archive copy; PDF dated 2017-06-05) lists ALK among v3's 60 rearrangement genes, and GENIE 20.0's design file lists ALK introns 18 to 20 for DFCI-ONCOPANEL-3. The 94% figure is traced: Sholl 2016, Supplemental Table 5, v1. |
| FoundationOne T5a and T7 (SETTLED 2026-11-23, see Q6) | Q6 | GENIE 20.0's design file has an explicit ALK intron-19 row for VICC-01-T5A and VICC-01-T7, the same row as in Duke's identical Foundation files. |
| Ellis 2014, Brown 2022, Lindeman 2013's 1% and the papers read as abstracts | Q2-Q5, Q8, Q14 | Listed below |
| NCCN NSCLC guidelines (National Comprehensive Cancer Network; DROPPED 2026-11-23) | Q1 | Behind a login, so the version cited can't be named. Dropped from the citations; Lindeman 2013, Recommendation 1.2, carries the point (see Q1). |

Below the table (2026-11-24, from C5):
- **Ellis LM et al., J Clin Oncol 2014;32(12):1277-1280** (Q8): the paper itself is unread (the publisher's copy couldn't be reached; not
  in PMC). Two open reprints of its table agree on a gain of 3.25-4 months and a hazard ratio of 0.76-0.80 for
  nonsquamous NSCLC: Cortinovis D et al., J Thorac Dis 2015;7:E541-E547, Table 1 (a baseline of 13 months; its own
  text says 3.5-4 months), and Fenchel K et al., Transl Lung Cancer Res 2016;5:115-119, Table 2 (adapted from Ellis; a
  baseline of 14 months). Optional: Table 1 from a library copy.
- **Brown S et al. 2022** (Q14): the release stays an inference, most likely NSCLC v2.1-consortium (a commit title in
  their code repository, on a change to the CRC data file only). Entry: their CRC code enters patients at
  `tt_cpt_report_mos`, which a code comment calls time to the date of genomic sequencing; the name suggests the report
  date. No NSCLC code was published, so their histology and centers can't be checked.
- **The four fifth-group papers read as abstracts only** (Q2): Frampton GM et al., Cancer Discov 2015; Awad MM et al.,
  J Clin Oncol 2016 (an open copy on Harvard DASH, not read); Mazieres J et al., J Clin Oncol 2013; Ou SI et al., J
  Thorac Oncol 2017 (open access, but not reachable when checked). Each is cited only for what its abstract states.
- **Q3's seven papers read as abstracts only**; every figure Q3 quotes is in its abstract. Closed: Chouaid C et al.,
  Target Oncol 2021;16:801-811; Huang Y et al., Lung Cancer 2022;172:117-123; Yang JC-H et al., Lancet Oncol
  2015;16:830-838. An open copy, not read: Kobayashi Y et al., Clin Cancer Res 2015;21:5305-5313 (a Kindai University
  thesis). Open access but not reachable when checked: Chiu CH et al., J Thorac Oncol 2015;10:793-799; Bazhenova L
  et al., Lung Cancer 2021;162:154-161; Girard N et al., Clin Lung Cancer 2022;23:571-577. Which amino acids each
  means by G719X and E709X is unread and not needed: the rules take them from Lindeman 2013, Table 12.
- **Lindeman NI et al. 2013, Table 12** (Q3): whether its 1% is of EGFR mutations, as the settings describe it, or of
  EGFR-mutated lung adenocarcinomas, as 2013 statement 6.3 (reaffirmed word for word in 2018) says, is not reconciled
  against the table itself. The rules take the table's variants either way.
- **Q4's four and Q5's five papers read as abstracts only:** Yang JJ et al., Clin Cancer Res 2014; Won JK et al., Ann
  Oncol 2015; Ulivi P et al., Clin Lung Cancer 2016; Guibert N et al., J Thorac Oncol 2017; Sebastian M et al., Lung
  Cancer 2021; Mellema WW et al., Lung Cancer 2015; Cserepes M et al., Eur J Cancer 2014; Justeau G et al., Lung
  Cancer 2022; Allegra CJ et al., J Clin Oncol 2016. The figures quoted match the abstracts; none is cited in the
  settings.

### C5. Before the lock: the transcripts, the MET splice guard, ROS1 and RET detection, and the citations left (checked 2026-11-24)

Each finding was checked against its sources, then checked a second time. GENIE counts behind these findings are
aggregate, from the CRC v2.0-public release only; no NSCLC genomic file was read.

**The transcripts: settled before download, from GENIE's pipeline, not the release's guide.**
- The NSCLC data guide (v5) names no annotation tool, transcript or GENIE release.
- GENIE annotates mutations with Genome Nexus (de Bruijn I et al., Cancer Res 2023;83:3861-3867, read in full;
  this cohort's samples were drawn from GENIE 11.1-public). Every version of GENIE's code since 2020 sets Genome
  Nexus to its UniProt transcript list (Sage-Bionetworks/Genie and annotation-tools on GitHub).
- That list gives MET ENST00000397752 (NM_000245), EGFR ENST00000275493 (NM_005228), ERBB2 ENST00000269571
  (NM_004448) and KRAS ENST00000256078 (NM_033360), the transcripts the rules assume. Genome Nexus's MSK list
  agrees for EGFR and MET, not for KRAS (ENST00000311936, NM_004985), so "either list gives the same EGFR
  transcript" (Q3) holds for EGFR and MET only.
- In the CRC v2.0-public release every MET, EGFR, ERBB2 and KRAS row is on those Ensembl transcripts, at all three
  centers, and MET's intron rows are numbered on NM_000245 (exon 14 is c.2888-c.3028).
- Direct proof needs the NSCLC file: a count by transcript when the download is checked.

**The `p.X1010_splice` guard.**
- It works only as a guard: the codon 963-1010 rule above it already counts every call it matches. A release
  without the label FAILs the download check, which forces a logged decision before outcomes.
- The label checks ignore the gene (and the variant class): any gene's `p.X1010_splice` satisfies MET's guard,
  and in the CRC release `p.G12C`, a checked label, occurs in NRAS (fewer than 11 rows) as well as KRAS. So the
  settings note's "fail if the release numbers MET another way" overstates the check as coded.
- `p.X1010_splice` is the right spelling (it labels the intron 14 donor and exon 15 acceptor on NM_000245). A
  `p.X963_splice` guard would add nothing: on the longer transcript that label becomes X981, still in the range.
- In public MSK data (not GENIE), MET `p.X1010_splice` occurs in 16 patients, so a false FAIL is unlikely.
- A per-rule count (each rule's matching calls and patients, masked below 11; for codon rules, the codons
  matched and the rule genes' calls outside them) is the only check that would show a rule matching nothing,
  including the nine codon-only rules (question 3's EGFR rules among them). It can't see a MET shift on its own,
  so it doesn't replace the guard.
- The locks hash files, not code, so a code change after the lock is no deviation (logged in the provenance
  log); a change to the settings text is.

**ROS1 and RET detection by panel.**
- Neither the readiness report nor the download check says anything about ROS1 or RET detection by panel; the
  limitation is only in `genotype.coverage.required`'s note, and parts of that note are wrong.
- ROS1 breaks mostly in intron 31 (Davies 2012) and also in introns 33 and 34 (Benayed 2019); RET mostly in
  intron 11, sometimes 10 or 7 (Kohno 2012; Lipson 2012). All read in full.
- RET introns 9-11 and ROS1 introns 32-34 are targeted on all eight capture panels (MSK's from its published
  intron lists, since GENIE has only MSK's exon rows; DFCI-ONCOPANEL-3's only through rows GENIE marks
  includeInPanel False). RET intron 7 isn't on MSK-IMPACT341, MSK-IMPACT410 or VICC. ROS1 intron 31 is targeted
  everywhere, but MSK leaves most of it out of its baits because of repeated DNA (Benayed 2019), and
  DFCI-ONCOPANEL-1 and -2 list about two-thirds of it and none of intron 35.
- So the note's "near-complete for RET and ROS1" overstates ROS1, and "RET's introns are partly missing on
  MSK-IMPACT341, MSK-IMPACT410 and VICC" undersells RET (only the rare intron 7 is missing).

**Found while checking.**
- **MET Splice_Region calls.** The CRC release writes calls 3 to 8 bases into an intron with the same
  `p.X..._splice` labels but classes them Splice_Region; the MET rules read Splice_Site only, so they stay in
  the reference. Some cause exon 14 skipping (c.3028+3A>T: Das R et al., Cancers (Basel) 2022;14:4814), and
  Drilon 2020 (Nat Med) counts polypyrimidine-tract and branch-point changes as exon 14 alterations. The note's
  reason ("no protein change") is wrong for this pipeline: such calls carry labels and are dropped by class.
- **ERBB2 except lists.** Five excepted changes have support in a cited source: G660R (active in Pahuja 2018)
  and V777M, S310P, L755M and L755W (on DESTINY-Lung01's eligible list, Li 2022, supplement Table S1). The trial
  list also names G776C, S and V, R678Q and T733I, at codons no rule reads. Bose 2013 doesn't support L755 (L755S
  causes drug resistance but doesn't transform cells); Robichaux 2019 does. The trastuzumab deruxtecan label
  names no variant, so "in line with the label" can't be checked.
- **Lindeman 2018** (read in full in its Arch Pathol Lab Med co-publication): ROS1 testing is for every patient
  with advanced lung adenocarcinoma, not every patient; BRAF, RET, ERBB2 and MET are expert-consensus panel
  statements; NTRK is named, among emerging markers, with no statement. It doesn't reprint the 2013 EGFR table
  but reaffirms the 1% statement.
- **Ellis 2014** stays unread (the publisher's copy couldn't be reached; not in PMC). Two open reprints of its table (Cortinovis
  2015, Table 1; Fenchel 2016, Table 2) agree on 3.25-4 months and HR 0.76-0.80 for nonsquamous NSCLC; the
  baseline is 13 or 14 months.
- **Other corrections:** afatinib's squamous approval is April 15, 2016 (not April 11); erlotinib's October 18,
  2016 change, and the crizotinib (ROS1), dabrafenib with trametinib and entrectinib dates, confirmed from the
  signed FDA letters; Kehl 2021's August 31, 2020 can't be confirmed for v2.0-public (the guide states no end
  date); Brown 2022's release stays an inference, and their code comment defines entry as the sequencing date.
- **Abstract-only papers:** every figure the registered texts take from them is in the abstract. Twelve of the
  sixteen fifth-group papers were read in full; Frampton 2015, Awad 2016, Mazieres 2013 and Ou 2017 as abstracts.

**Proposed answers (2026-11-24):**
- **The transcripts: done** from GENIE's pipeline; the settings note names the transcripts and their source, and the check after download
  counts the NSCLC file's rows by transcript before any outcome is seen.
- **The `p.X1010_splice` guard: both.** Before the lock, make the label check gene-aware (pipeline), so the note's sentence is true.
  Before the download is checked, add the per-rule count and a transcript check (pipeline, report-only or REVIEW). No
  `p.X963_splice` guard.
- **ROS1 and RET detection: both.** Correct and register the ROS1 and RET limitation (the note, then the
  registration text), and add one data-free line to the readiness report for fusion genes the groups count but the coverage
  rule doesn't require (pipeline).
- **MET Splice_Region: no rule change.** Reword the note's list of what stays in the reference; after download,
  list MET's calls near exon 14 by class (counts only) before any outcome is seen. Adding Splice_Region would
  take calls of unknown effect, some of them exonic.
- **ERBB2: no rule change.** State the five excepted changes, and the trial-list codons no rule reads, as left
  in the reference, in the source and the note. They are rare, and the group is described only (question 13).
  The alternative is to remove the five from the except lists.
- **Ellis: name the reprints** (Cortinovis 2015, Table 1; Fenchel 2016, Table 2) and say the paper wasn't read.
  The bar stays 3 months.
- **The rest as corrections:** the Lindeman 2018 wording, Bose and L755, the trastuzumab deruxtecan sentence,
  the dates, Kehl's date as approximate, and Brown's release and entry wording.
- Optional by hand, blocking nothing: Ellis's Table 1 (a library copy), and the full texts of Frampton 2015,
  Awad 2016 (an open copy on Harvard DASH), Mazieres 2013, Ou 2017 (open access, not reachable when checked)
  and Kobayashi 2015 (an open thesis copy).

**Decided (2026-11-24) by the study author, as proposed.** Written 2026-11-24: the settings, tests and
docs (935 tests passed with R, CRC lock unchanged; no code changed). The four pipeline pieces proposed above (the gene-aware label check, the per-rule count, the transcript check and the readiness-report line) were listed as work before the lock, and were built later the same day.

### C6. After the build: two settings-note fixes (checked 2026-11-24)

Building the per-rule count and the transcript check (C5) turned up two places where `genotype.groups`' note no
longer matched the pipeline. Both were checked against the sources, each finding was checked a second time, and
the result was reviewed once more. GENIE counts behind them are aggregate, from the CRC v2.0-public release only,
and no NSCLC genomic file was read.

- **Except lists.** The note said "The download check never reads except lists". The per-rule count now applies
  them, through the cohort's own matching, but nothing compares their text with the release: not the download check,
  the settings check, the screen or the readiness report. A misspelled entry would let its rule count the change it
  was meant to keep out, and no check flags it. The listing after download shows the ALK, ROS1 and RET fusion
  descriptions, so it can check the six intragenic texts by eye, not the 53 MET, ERBB2 and EGFR entries. No test
  pinned MET's except list (D1010A, E, G and V); the test added with these fixes does.
- **BRAF's transcript.** Genome Nexus's UniProt list pairs BRAF's ENST00000288602 with NM_004333.4. On GRCh37, the
  genome build the CRC release uses, both are the same 766-amino-acid protein, with V600E at codon 600 (NCBI RefSeq,
  Ensembl's GRCh37 service and its variant predictor), and every CRC BRAF row is on ENST00000288602, with RefSeq
  NM_004333.4. In Ensembl release 116, on the newer GRCh38 build, that ID is an 806-amino-acid protein, on which V600E
  is p.V640E; BRAF's current reference transcript there (ENST00000646891, NM_004333.6) keeps V600E. The download check
  ignores ID versions, so its p.V600E label check, not the transcript count, would catch a release numbered that way.

**Proposed (2026-11-24):** reword the except-list sentence and add BRAF's pair and BRAF in the CRC-release
sentence, in one edit, since both are in the same paragraph. The first wording drafted ("so their text is checked
by eye against that listing") would register a check the listing can't do for the 53 mutation entries, so the
sentence names the intragenic texts. Optional: the cost for the MET, ERBB2 and EGFR entries, and a sentence on
BRAF's numbering on GRCh37 and in Ensembl release 116. Also: the cohort spec's comments made to agree; one test
pins the note's fixes and MET's rules.

**Decided (2026-11-24) by the study author: both fixes, with the optional parts.** Written 2026-11-25: the settings
note, the cohort spec's comments and one test (936 tests passed with R, CRC lock unchanged).

## The pipeline work, done 2026-11-15

Items 1-5 of the list in C3 are built and tested on made-up data. Each is a general feature: the study
author's answers change only the settings' values.

| Item | What the pipeline does now | The setting it reads |
|---|---|---|
| 1. Fusions | The adapter reads `data_fusions.txt` (columns `Hugo_Symbol`, `Tumor_Sample_Barcode`, `Fusion`) into the results table as kind `fusion`, with the fusion's description as its variant. A fusion has a row for each gene in it, so a rule on ALK finds EML4-ALK through its ALK row. The download check confirms the fusion genes the groups count are in the file, and flags any fusion whose description names one of them but which has no row for it on that sample (a rule on the gene would miss it) | none |
| 2. Fusion-detecting panels | For each gene listed, a panel covers it only if it is on the list, whatever its gene list says. The screen says where fusion detection is taken from; it warns about a listed panel the data don't have, and the download check fails on one | `genotype.coverage.fusion_panels` |
| 3. Described only | A listed group is described in every analysis, never compared, whatever its size. It has no entry in `smallest_group.if_short`, and the reference can't be one | `genotype.described_only` |
| 4. The site-code check | It runs only when an analysis that runs leaves out patients with another primary of this cancer; otherwise it, and the check on near spellings in the non-index file, are skipped, with the reason. It still runs for the CRC study, whose S1 reads it | none |
| 5. Targeted drugs in the reference | The adapter reads `regimen_drugs`. For each driver listed, the screen notes how many of the reference group's eligible patients received one of its drugs at any time, masked ("none", "<11", a count, or "all but fewer than 11"; if two drivers' counts differ by fewer than 11, every count is shown as a range, since drivers share drugs); nobody changes group. A drug counts when its name appears in the regimen's drug text as a whole name, ignoring case ("Erlotinib" is found in "Erlotinib Hydrochloride"). The download check flags a listed drug the regimen file doesn't name | `genotype.reference_drugs` |

The CRC study is unchanged: its settings give the three new choices empty values, and the phase 1 acceptance
on the real CRC files still passes.

**In the settings file now (updated 2026-11-24):** Q6's answer is written. `genotype.coverage.fusion_panels`
lists the eight capture panels and `genotype.coverage.applies_to` is `all_groups`, both with `made_by` "NSCLC
study author"; SA11 and SA12 are switched off, and the center variable's levels are DFCI, MSK and VICC. Q10's
answer is recorded too: no PD-L1 analysis (the analyses' source and note), and `biomarker.unknown_max_share`
marked decided, unused. Q1's values are written too (2026-11-23): the histology rule as "in" the three
labels, SA10 switched off, and the three histology adjustment levels. `cohort.rules`, `analyses` and
`adjustment.variables` keep `made_by` "draft, decision pending", and their source or note records the
decision (C3). Q2's values (decided and written 2026-11-23): the fifth group, the renamed reference
(decided) and SA4 deleted; and, since the settings are otherwise refused, one of
`smallest_group.if_short` and `genotype.described_only` names "Other recognized driver" as an interim form
pending Q13 (the drafted default: "describe" in `if_short`). Q3's three EGFR rules (decided and written
2026-11-23) are in the fifth group; `coverage.required` is unchanged. Q4 (decided 2026-11-24) keeps the
draft order, so it changes no value; its reasons, limitations and trigger are written (2026-11-24) into
`genotype.groups`' source and note, SA3's reason into the analyses' source, and a line that SA3 stays out
into their note. Q5 (decided 2026-11-24) joins the two KRAS groups into KRAS mutant, in the groups and in
`if_short`, and adds SA13 (written 2026-11-24). The other two new choices still have empty values:
`described_only` (Q13 provisional only) and `reference_drugs`, so no drugs are counted (C1 provisional
only). (Later on 2026-11-24 every choice was decided and written, with `made_by` "NSCLC study author",
`described_only` and `reference_drugs` included; the settings file has the current values.)

### What the provisional answers would write

The exact values. Decided answers go into the settings as made by the study author (C3): Q6's fusion panels
and Q1's three values below are there now (both written 2026-11-23). Q2's values (decided 2026-11-23) are
below too, with the interim Q13 form they need; they were written 2026-11-23. Q3's three EGFR rules, decided and
written the same day, are below as well, in the fifth group. Q4 (decided 2026-11-24) keeps the order below;
Q5 (decided 2026-11-24) makes the two KRAS groups one, as `if_short` below shows.
`cohort.rules`, `analyses`, `adjustment.variables` and `genotype.groups` still hold undecided parts, so their
`made_by` stays "draft, decision pending", and each one's source or note records the decisions (Q1, Q2, Q3,
Q4). The rest are
provisional answers and stay out of the settings until decided. (Later on 2026-11-24 every choice was decided and written, some differently from the block below: `reference_drugs` has four rows (C1), histology two adjustment levels (Q11), `described_only` names Other recognized driver and `if_short` doesn't (Q13 = B), the ALK fusion rule (not shown below, where the drafted groups are called unchanged) and the ROS1 and RET fusion rule except the intragenic rows (the fusion rows), and `missing_data.imputation_model` is set (Q11). The comments below marked open, provisional or waiting predate those decisions; the settings file has the current values.)

```yaml
cohort:
  rules:                    # Q1 = B, decided 2026-11-23: the histology rule only; the other rules are unchanged
    value:
      - id: histology
        label: "Nonsquamous: adenocarcinoma, carcinoma, other or mixed (blank kept)"
        all_of:
          - {field: histology, op: in, values: ["Adenocarcinoma", "Carcinoma", "Other histologies/mixed tumor"],
             normalize: trim, missing: pass}
genotype:
  groups:                   # Q2 = C and Q3 = C, decided 2026-11-23: the four drafted groups, unchanged, then these two
    value:
      - name: Other recognized driver
        any_of:
          - kind: fusion
            genes: [ROS1, RET]
          - kind: mutation
            genes: [BRAF]
            variants: ["p.V600E"]
          - kind: mutation
            genes: [MET]
            variant_classes: [Splice_Site]
            codon_ranges: [[963, 1010]]
          - kind: mutation          # the guard: assigns no one new; the download check FAILs if the label is absent
            genes: [MET]
            variant_classes: [Splice_Site]
            variants: ["p.X1010_splice"]
          - kind: mutation
            genes: [MET]
            variant_classes: [Missense_Mutation]
            codons: [1010]
            except_variants: ["p.D1010A", "p.D1010E", "p.D1010G", "p.D1010V"]
          - kind: mutation
            genes: [ERBB2]
            variant_classes: [In_Frame_Ins]
            codon_ranges: [[770, 831]]
          - kind: mutation
            genes: [ERBB2]
            variant_classes: [Missense_Mutation]
            codons: [310, 659, 660, 755, 769, 777, 842]
            except_variants: ["p.S310A", "p.S310C", "p.S310P", "p.S310T",
                              "p.V659A", "p.V659F", "p.V659G", "p.V659I", "p.V659L",
                              "p.G660A", "p.G660C", "p.G660R", "p.G660S", "p.G660V",
                              "p.L755F", "p.L755M", "p.L755V", "p.L755W",
                              "p.D769A", "p.D769E", "p.D769G", "p.D769V",
                              "p.V777A", "p.V777E", "p.V777G", "p.V777M",
                              "p.V842A", "p.V842E", "p.V842G", "p.V842L"]
          # Q3 = C, decided 2026-11-23: the three EGFR rules, after Q2's seven
          - kind: mutation
            genes: [EGFR]
            variant_classes: [Missense_Mutation]
            codons: [709, 719, 768, 790, 858, 861]
            except_variants: ["p.G719R", "p.G719V",
                              "p.S768C", "p.S768G", "p.S768N", "p.S768R", "p.S768T",
                              "p.T790A", "p.T790K", "p.T790P", "p.T790R", "p.T790S",
                              "p.L858P", "p.L858Q", "p.L858R", "p.L858V",
                              "p.L861M", "p.L861P", "p.L861V"]
          - kind: mutation
            genes: [EGFR]
            variant_classes: [In_Frame_Ins]
            codon_ranges: [[729, 761], [762, 823]]
          - kind: mutation
            genes: [EGFR]
            variant_classes: [In_Frame_Del]
            codon_ranges: [[709, 710]]
      - name: No recognized driver
        none_of_the_above: true
  reference:                # Q2 = C, decided: made_by "NSCLC study author"
    value: No recognized driver
  described_only:           # interim Q13 form: empty until Q13 is decided (Q13 = B, provisional: [Other recognized driver])
    value: []
  coverage:
    fusion_panels:          # Q6 = A, decided: in the settings since 2026-11-23
      value:
        ALK: [DFCI-ONCOPANEL-1, DFCI-ONCOPANEL-2, DFCI-ONCOPANEL-3, MSK-IMPACT341, MSK-IMPACT410, MSK-IMPACT468,
              VICC-01-T5A, VICC-01-T7]
  reference_drugs:          # C1 = B (provisional): names as the NSCLC data guide's Appendix 2 writes them
    value:
      EGFR: [Afatinib Dimaleate, Erlotinib Hydrochloride, Gefitinib, Osimertinib]   # erlotinib: C1's caveat (open)
      ALK: [Alectinib, Brigatinib, Ceritinib, Crizotinib, Lorlatinib]
      ROS1: [Crizotinib, Entrectinib]
      BRAF V600E: [Dabrafenib, Trametinib]   # open (C1): consider adding Vemurafenib
      NTRK: [Entrectinib]                    # open (C1): suggested dropped, since NTRK stays in the reference
smallest_group:
  if_short:                 # interim Q13 form (the drafted default), marked "TO DECIDE: question 13"
    value:
      EGFR common: block
      ALK fusion: describe
      KRAS mutant: describe              # Q5 = D, decided 2026-11-24
      Other recognized driver: describe
      No recognized driver: block
adjustment:
  variables:                # Q1 = B: the histology entry only; the rest waits on Q11
    value:
      - {field: histology, form: categorical, keep: [Adenocarcinoma, Carcinoma, Other histologies/mixed tumor],
         reference: Adenocarcinoma}
# missing_data.imputation_model: waits on Q11 (open). Under option (a): engine chained_equations, categorical method polyreg.
analyses:                   # Q1 = B: SA10 only; SA7 (adenocarcinoma only) stays as it is. Q2 = C: SA4 is deleted (no entry)
  value:
    - id: SA10
      run: false
```

- **Histology rule (Q1):** written as "in" the three labels, so the download check confirms each label is in
  the cancer file (C3). Blanks pass (`missing: pass`): kept, and stated in the plan. The label is quoted
  because it holds a colon. Its source is Lindeman 2013, Recommendation 1.2 (C4); NCCN is dropped.
- **SA10:** switched off, since it would repeat the primary. SA7 stays.
- **Histology levels:** "Squamous cell" leaves, and Adenocarcinoma is the reference. How a blank histology is
  handled in the model waits on Q11. (Decided 2026-11-24 at Q11: a blank histology counts as missing, and Carcinoma and Other histologies/mixed tumor merge into one level, "Carcinoma or other".)
- **Imputation:** a placeholder only. Q11's choice among options (a) to (c) decides whether
  `missing_data.imputation_model` is set; it must be settled before the lock. (Set by Q11, decided 2026-11-24: chained equations, whose logistic and multinomial draws carry mice's guard against perfect prediction (augmented records), added the same day.)
- **Checked 2026-11-23:** a copy of the settings with the three Q1 changes loads, and the 106 tests in
  `tests/test_nsclc_spec.py`, `tests/test_alk_sensitivity.py` and `tests/test_settings.py` pass against it. On
  the made-up NSCLC-shaped test files, the stage IV squamous patients leave at the histology rule, SA10 shows
  as switched off, and the histology label check passes.
- **Fusion panels:** the three hotspot panels (UHN-48-V1, UHN-50-V2, VICC-01-SOLIDTUMOR) are left off, so
  their patients are unassignable, as Q6 = A says. The panel names are the release's own (its release list).
- **The fifth group (Q2 and Q3, decided):** the seven rules Q2 describes, with the MET and ERBB2 except
  lists in full, then Q3's three EGFR rules. The four drafted groups come first and stay unchanged, so a
  main driver wins (Q2): an EGFR common tumor that also carries T790M stays EGFR common. Q4's answer (A,
  decided 2026-11-24) keeps the four drafted groups' order. The ERBB2 and MET scope options (Q2) and the MET
  numbering check (C3) stay open. (Both decided 2026-11-24: none of the optional scope changes is taken, and the MET numbering check is settled at C5.)
- **The reference (Q2, decided):** "No recognized driver", with `made_by` "NSCLC study author". Its note
  says it means no recognized driver found by the first panel's DNA sequencing (C1), with NTRK fusions kept
  in it.
- **The interim Q13 form:** "Other recognized driver: describe" in `smallest_group.if_short`, with
  `described_only` empty, both marked "TO DECIDE: question 13". It is the drafted default, so a provisional
  answer stays out of the settings. Under Q13 = B (provisional) instead, `described_only` becomes
  [Other recognized driver] and the `if_short` entry goes. The settings refuse the group named in both
  places, or in neither.
- **SA4:** deleted, not just switched off: switched off, it still names the old reference, and the settings
  are refused. SA5 onward keep their ids.
- **The EGFR rules (Q3 = C, decided 2026-11-23):** missense changes at codons 709, 719, 768, 790, 858 and
  861, minus 19 except entries; in-frame insertions anywhere in exons 19 and 20 (codons 729-761 and
  762-823); and in-frame deletions touching codon 709 or 710 (written for E709_T710delinsD). EGFR common
  stays as drafted. No optional change is taken, so de novo T790M (T790M without a common EGFR variant) and
  L858M join the fifth group.
  `genotype.groups` keeps `made_by` "draft, decision pending", since the fusion rows and the MET and ERBB2
  scope are open (both decided 2026-11-24, when `genotype.groups` became decided too); its source cites Lindeman 2013, Table 12 (C4). Tests for the three rules were written with them
  (C3); the before-lock work is in C3.
- **Coverage (Q3 = C):** `genotype.coverage.required` is unchanged: EGFR codons 729-761 and 858, KRAS
  12, 13 and 61, and ALK's whole gene. Its note's "TO DECIDE: follows question 3" is answered: every capture
  panel covers EGFR exons 18-21 (Q2), and the panel files list genes only, so adding C's codons would change
  no one.
- **Checked 2026-11-23 (Q2):** a temporary copy of the repository with these Q2 values loads under both Q13
  forms, and is refused with the group named in both places or in neither.
  - With the settings change alone, 6 tests fail: 4 in `tests/test_nsclc_spec.py` and
    `tests/test_settings.py` (the old name, the decided set, and the rehearsal download check, since the
    made-up files have no MET or V600E call) and 2 in `tests/test_alk_sensitivity.py` (the old name).
  - With the test edits, 719 pass (20 skipped).
- **Drugs:** every name was checked on 2026-11-15 against the release's own list of drugs (data guide, Appendix 2),
  so each can be found in the regimen file. Each drug's tie to its driver is to be sourced to its FDA label, as C1
  says; not checked yet. Crizotinib appears under ALK and ROS1, and entrectinib under ROS1 and NTRK, so the counts
  are per driver and overlap: they are never added up. Afatinib and erlotinib have uses that need no EGFR mutation:
  see C1, where keeping or removing erlotinib is open. (Decided 2026-11-24 at C1: four rows, their approval dates
  from the Drugs@FDA letters; erlotinib has a row of its own, ALK and ROS1 share one, and there is no NTRK row.)
- **Drugs the release's list doesn't have,** so they can't be counted: larotrectinib (NTRK), selpercatinib and
  pralsetinib (RET), capmatinib and tepotinib (MET exon 14), sotorasib (KRAS G12C) and dacomitinib (EGFR). None is
  in the list's text, nor are their trial code names, even with line breaks removed. The list has an entry "Other
  antineoplastic", and drugs given in a trial are masked as "Investigational Drug", so a missed driver treated with
  one of these drugs, or in a trial, can't be seen. Trastuzumab deruxtecan (ERBB2 mutations) isn't on the list
  either (C1). (C1, 2026-11-24: an earlier version of the guide's master list names some of these drugs, so after
  download the regimen file is searched for them, as `reference_drugs`' source lists; one found is a deviation
  decision, made before any outcome is seen.)
- **Open (C1): which fifth-group drugs to count.** C1 gives the facts and a suggested list. ERBB2 mutations are in
  the fifth group (Q2, decided), so the trastuzumab drugs no longer wait on Q2; vemurafenib (on the release's list,
  not FDA-approved for lung cancer) and cabozantinib (RET, off label) are part of the same choice. Also open:
  whether the KRAS groups need a list at all (sotorasib isn't on the release's list). (Decided 2026-11-24 at C1:
  vemurafenib joins the BRAF V600E row, and there is no MET, RET, ERBB2, KRAS or NTRK row.)

**One more question found while building item 1, for the study author (widened 2026-11-23, after Q2 = C):
which ALK, ROS1 and RET fusion rows count.**
- Every fusion row naming one of these genes counts, whatever its partner or frame, including a row a lab
  describes under the gene with no partner named.
- The fifth group's rule counts every ROS1 or RET row, so the answer now shapes the primary reference, not
  SA4 (deleted). NTRK drops out of the question, since it stays in the reference.
- The rules can drop rows only by their exact description (`except_variants`), not by partner or reading
  frame.
- **Open (the study author's choice):**
  - A. Count every row, as the settings are written now; or
  - B. List the release's ALK, ROS1 and RET fusion descriptions after download, and record any row dropped as
    a deviation, before any outcome is seen.
- **Checked 2026-11-24, on the CRC v2.0-public fusion file (aggregate counts only):**
  - Rows that name no second gene, a rearrangement inside the gene, are 41% of fusion rows at all three
    centers. They are written "GENE-intragenic" at MSK and VICC and "GENE-INTRAGENIC" at DFCI.
  - The reading frame is filled at MSK only (DFCI blank, VICC "unknown"), so a frame rule can't be applied
    evenly.
  - DFCI writes a row for each gene on its panel, each with its own gene first ("A-B" under A, "B-A" under
    B), so a fusion is missed only when its partner is off the panel. ALK, ROS1 and RET are on both DFCI
    panels, so no adapter change is needed. The adapter's comments saying "one row per gene in each fusion"
    should be corrected.
- **Proposed answer (2026-11-24): option C, written now.** Count every row that names a second gene, in any
  frame. Leave out the intragenic rows by their exact text, both spellings (six entries in the rules' except
  lists). After download, list the ALK, ROS1 and RET descriptions; any further drop is a deviation recorded
  before outcomes. Add tests: an intragenic row isn't counted, and a DFCI-style pair is.
- **Decided (2026-11-24) by the study author: option C.** Written 2026-11-24,
  with 21 tests in `tests/test_fusion_rows.py`; the adapter comments and the DFCI-style fixture
  (pipeline items before the lock) are done.
