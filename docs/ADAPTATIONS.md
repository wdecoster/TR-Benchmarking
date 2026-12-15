# Adaptations: what we changed to get each tool to run

Running a tool "as published" often needs small changes: a pinned dependency, a catalog converted to the tool's
format, a flag the tool requires. Each of those is a choice that can influence a result, and some of them are
choices the tool's developers might make differently. This page lists **every such change** in one place, with the
reason and the evidence, so that tool developers and readers can check them and say so.

**Developers, please comment: this is the place to tell us how to do better with your tool** (see [DEVELOPERS.md](DEVELOPERS.md)). **How to comment:** open an issue with the template "Comment on an adaptation" and give the ID. A change is removed
or replaced when its developers (or anyone, with evidence) show a better option; the benchmark is then rerun for
that tool and the change is recorded here. Maintainer's conflict of interest (STRdust, inquiSTR): see
[FORK.md](FORK.md); the same list applies to every tool.

Where a change affects results the effect is stated if known, otherwise "not measured".

## Input data (all tools)
| ID | What we did | Why | Evidence | Effect on results |
|---|---|---|---|---|
| A-input-1 | The input CRAMs have no `@SQ UR` tags. | Without it htslib cannot look for an obsolete path; the paper did the same for the same reason ("we had to re-header these samples"). | medaka [#574](https://github.com/nanoporetech/medaka/issues/574); the paper's methods | None expected. |
| A-input-2 | Tools that do not hand the FASTA to htslib (vamos, ATaRVa 0.7.1, mahi-mahi, medaka) read the CRAM via `REF_PATH`, an MD5-keyed cache built from the same FASTA. | Without it, vamos exited 0 with an empty VCF, ATaRVa failed, medaka skipped every locus. | Run log, 2026-11-17 and 2026-11-22 | None expected: same reference sequence. |
| A-input-3 | A task fails when htslib reports a decode error (`Failure to decode slice`, `Unable to fetch reference`). | Failing silently produced empty or partial output that looks like a result. | As above | Prevents invalid results. |

## Per tool
| ID | Tool | What we did | Why | Evidence | Effect on results |
|---|---|---|---|---|---|
| A-medaka-1 | medaka 2.1.1 (paper version) | Container with **pyabpoa 1.5.5**, and the version check in `medaka/tandem/tandem.py` changed from `1.5.1` to `1.5.5` (the only code change). Build: `containers/medaka`. | With pyabpoa 1.5.1 (the version 2.1.1 checks for) the run dies silently in the consensus stage on HG002 (two attempts here). Upstream attributes this to abpoa; 1.5.5 resolves it; medaka 2.2.1 ships with a newer one. | [#583](https://github.com/nanoporetech/medaka/issues/583) (reporters used the same patch) | Unknown. We could not confirm which pyabpoa the paper used. |
| A-medaka-2 | medaka 2.1.1 | Image based on Debian 12. | Newer glibc refuses the PyTorch build that 2.1.1 resolves to. | `containers/medaka` | None expected. |
| A-abacus-1 | abacus 3.0.0 | Catalog converted from the benchmark catalog to abacus JSON, one `(MOTIF)*` per locus with the BED interval as `ReferenceRegion` (`scripts/make_abacus_catalog.py`); `--add-consensus-to-vcf`; no report. Run **before** the developers advised on the conversion (asked on abacus issue #32, 2026-12-02). | abacus has no BED input; its catalog format is documented in its README. Our intervals do not end on whole repeat units, abacus builds consensus from whole units. | `docs/run_log` 2026-12-02; chr20 test: 1,607 of 1,970 alleles identical to truth, 208 consensus a strict substring of the truth allele | Probably lowers abacus' accuracy (the other tools take the interval as given); to be updated with the developers' answer. abacus is designed for disease loci, not for 43,009 generic loci. |
| A-abacus-2 | abacus 3.0.0 | Two loci are left out of the abacus catalog (`catalogs/benchmark-catalog-v2-minus2.abacus.json`, 43,007 of 43,009 loci): `chr4-49709330-49709463` (42 bp motif) and `chr5-49659093-49659117` ((AATGG)n), both pericentromeric. The evaluation uses the full catalog, so the two loci count as not called, as for any tool that does not call a locus. | On the stage B input abacus computed 43,007 loci in about 2 h (16 threads) and then did not finish these two in the remaining 2 h of a 4 h deadline run; an earlier run on the same input was stopped by hand after 2 d 9 h with one worker at full CPU. Whether they ever finish is not known and was not pursued (decision of the maintainer: a tool meant for millions of loci that needs days for a locus is not usable here either way). | abacus.log of the 4 h run (`docs/run_log` 2026-12-07 15:00): all other loci logged as computed by 12:04, none of these two. | Removes at most 2 of 43,009 loci from abacus' result (both counted as not called). The reported run time is that of the run without these two loci; with them abacus did not finish in 4 h. |
| A-treat-1 | TREAT assembly mode (otter), test only, not on the dashboard | Calls are read from the assembled sequences in `otter_local_asm/<chrom>.fa` (the sequence over the catalog interval = the assembled sequence without 20 bp of padding on both sides, `-wAss` default), not from the VCF; the VCF supplies the region (ID column) and the QC status. A region with one assembled allele is a homozygous call. The catalog BED is passed as chrom, start, end, locus ID; TREAT reads the BED start as 1-based, so the region equals the catalog locus by name and its `GT_LEN` is the catalog length + 1. | TREAT's VCF is not a standard VCF (FORMAT keys and values joined by `;`, bcftools cannot read it), has no allele sequences and writes genotypes as `0\|0`; `GT_LEN` is off by one against the catalog. On chr20 (992 loci) the trimmed assembled lengths equal the truth in 97.9 % of the truth loci (the VCF `GT_LEN` minus 1 gives the same), and the trim (20,20) gives the best sequence match of all tested offsets (897 of 985 loci exact, next best 3). | `docs/run_log` 2026-12-07 15:40-16:00; `evaluate/calls._read_treat` | Needs `-wAss` = 20; one thread; ploidy 2 for all loci (chrX/chrY of XY samples would need `-p 1`); input must be BAM (TREAT reads no CRAM). Reported to the developers: holstegelab/TREAT#7 (VCF format), #8 (CRAM input), #9 (BED start, GT_LEN + 1). |
| A-treat-2 | TREAT branch `fix-vcf-format-and-coordinates` (220ef5b; the developers' answer to holstegelab/TREAT issues #7 and #9), test only, not on the dashboard | The branch writes a standard VCF (`:`-separated FORMAT, `ALT` = assembled alleles, `GT` = allele indices, `POS` = BED start, `END`, `GT_LEN` without the anchor base). `evaluate/calls.py` `_read_treat_standard` reads it (detected by the `##TREAT_coordinates` header line): each haplotype's sequence is `REF`/`ALT` without the leading anchor base; QC other than PASS is a no-call. The older format (A-treat-1) is still read. On chr20 (992 loci) the branch and the old build give identical metrics. | Check on chr20 of the stage B input, 2026-12-11 |
| A-atarva-1 | ATaRVa 0.5.0 | Own image from PyPI 0.5.0 with dependencies as of the release date (`containers/atarva`). | No image of this version exists; the paper used a local conda environment. | `containers/atarva` | Not measured. |
| A-atarva-2 | ATaRVa ≥ 0.7 | `atarva genotype` instead of `atarva` as the command. | The command changed in 0.7. | tool help | None. |
| A-atarva-3 | atarva 0.5.0, 0.7.1 (image) | The images are rebuilt with `AVX2=1` so that pyabpoa is compiled for AVX2 and not `-march=native`. | pyabpoa has no wheel for this Python and the original images were compiled on an AVX-512 CI runner: `import pyabpoa` died with "Illegal instruction" on an AVX2-only CPU (i7-1265U). | run log 2026-11-24 | None expected (SIMD width does not change abPOA's results); to be confirmed by comparing the calls digest of the rebuilt image with the earlier server run. The server results come from the first images. |
| A-vamos-1 | vamos "3.0.5" | The upstream tags v3.0.4, v3.0.5 and v3.0.6 point to the same commit (d45c4d0), whose binary reports 3.0.4; "3.0.5" is that commit. | Tag situation upstream. | FORK.md | None: same code. |
| A-strdust-1 | STRdust 1.x | Where the reads carry no HP tags (the pathogenic panel), `--unphased ward` is used: the option needs a strategy and `ward` is the documented general choice. On the haplotagged HG002 input STRdust 1.6.0 runs in its default (phased) mode. | Without phase tags the default mode cannot split the reads into haplotypes. | STRdust help | On HG002 the unphased mode of the same code gives 92.7% exact length against 97.1% phased (run log 2026-12-07). |
| A-strdust-2 | STRdust (post-processing) | VCF sorted with `sort` without `-V`. | The 1.x biocontainer has busybox `sort` without `-V`. | Run log 2026-11-17 | None: same order for chr1–22, X, Y. |
| A-strdust-3 | STRdust 1.4.2 (history) | Own image from the GitHub release binary (sha256 checked) and a patch release re-run, while bioconda had no image yet. | 1.4.2 changed results: 1.4.1 wrote `CLUSTERFAILURE` records (GT 0/0, reference length) that were sometimes a bug. | `containers/strdust`; user decision 2026-11-22 | No longer applies: the current set uses STRdust 1.6.0 from its bioconda image; 1.4.x is not on the dashboard. |
| A-mahimahi-1 | mahi-mahi 1.0.0 | `region_merge_distance=25`. | The catalog has loci 26 bp apart; with the default (50) mahi-mahi stops instead of genotyping them separately. | FORK.md | Loci within 50 bp but ≥ 25 bp apart are genotyped separately rather than merged. |
| A-mahimahi-2 | mahi-mahi 1.0.0 | Per-locus plots off. | Plots are meant for a few dozen loci, not 43,009. | FORK.md | None for calls. |
| A-mahimahi-3 | mahi-mahi 1.0.0 | **1,000 loci with a 1 bp motif removed** from its catalog (42,009 loci); they stay in the denominator as **not called** in the main (all-loci) analysis, marked as "not supported". | mahi-mahi refuses single-base motifs and one such locus stops the whole run. | Run log 2026-11-21 | mahi-mahi's call rate over all loci is lower by 1,000 loci (2.3 points); every tool is also reported without 1 bp motifs (analysis `no_homopolymers`). |
| A-mahimahi-4 | mahi-mahi 1.0.0 | Own catalog file converted from the medaka catalog (`scripts/make_mahimahi_catalog.sh`). | Different catalog format. | FORK.md | None expected. |
| A-mahimahi-5 | mahi-mahi 1.0.0 | In sensitive mode `min_region_coverage=1`, `min_read_support_per_allele=1`. | Closest equivalent of the other tools' "min reads 1". | FORK.md | mahi-mahi still keeps a minimum of 3 reads per cluster. |
| A-inquistr-1 | inquiSTR 0.28.1 | Same catalog file as STRdust; phased mode; `--haploid chrX,chrY` for XY; `--support 1` in sensitive mode; `--unphased` only without HP tags. | Mirrors the closest comparable tool. | FORK.md | Output is length-only; sequence-based metrics are not available. |
| A-inquistr-2 | inquiSTR 0.28.3 | Own image from the GitHub release binary (sha256 checked). | No bioconda image yet (0.28.2 released 2026-11-22, 0.28.3 on 2026-11-23). | `containers/inquistr` | None: the release binary. |
| A-inquistr-3 | inquiSTR 0.28.3 | Also run with `--unphased` on the haplotagged input (`inquistr_unphased`, reported next to the default). | Compares phased and unphased calling; the paper ran STRdust with `--unphased` on haplotagged data. | FORK.md | A second result set, not a replacement. |
| A-inquistr-4 | inquiSTR 0.28.2 → 0.28.3 | None (withdrawn). We first ran the inquiSTR tasks one at a time, then dropped that when 0.28.3 was released. | With 0.28.2 the phased and `--unphased` runs at the same time both failed with `Malformed line in TSV (expected 9 columns, got 16)`. The developer's assessment: processes in separate containers can have the same PID and write the same temporary file in the shared /tmp; 0.28.3 prevents this. | run log 2026-11-23 | 0.28.2 gave no results; 0.28.3 is the version we report. |
| A-inquistr-5 | inquiSTR 0.28.3 → 0.28.4 | 0.28.4 replaces 0.28.3 in the `current` set. | With 0.28.3, `--unphased --support 1` (sensitive mode, unphased variant) crashed with a Rust panic (`assertion failed: min <= max`); the developer fixed it in 0.28.4. | run log 2026-11-24 | The default-mode results of 0.28.3 are kept (a patch is re-run only if the developer says it changes results); the sensitive mode of both variants is run with 0.28.4. |
| A-inquistr-6 | inquiSTR 0.31.0 → 0.33.0 | 0.33.0 replaces 0.31.0 in the `current` set (minor releases). Command unchanged. 0.32.0 writes a haploid GT (`1` or `.`) with `--haploid` instead of `1/.`; 0.33.0 handles several phase sets per locus (split by length), uses untagged reads when a haplotype has fewer than `--support` tagged reads, skips secondary alignments and counts a split read once per locus (through its primary alignment, with its largest length change). | New release; the behaviours were tested on the pathogenic panel and on chr20 with benchmark binaries (run log 2026-12-03). | `docs/run_log.md`; `evaluate/calls.py` and `scripts/extract_pathogenic_lengths.py` read the haploid GT | Not measured on the full HG002 input yet (waits for the single-flow-cell input). On the pathogenic panel the benchmark binaries gave 31/41 alleles within 10 % (0.31.0: 29/41) with the expansions kept. |
| A-inquistr-7 | inquiSTR 0.33.0 | The dashboard shows the phased mode; the unphased mode (`inquistr_unphased`) is run and kept but not shown. | On the single-flow-cell input (consistent HP/PS tags) phased has the higher exact-genotype share (97.1 vs 96.1 %); the earlier preference for unphased came from the pooled input's inconsistent tags. Pathogenic panel: identical in both modes. | decisions.md of the planning repo, 2026-12-07 | None: both modes remain in the result files. |

## Evaluation and timing
| ID | What we did | Why |
|---|---|---|
| A-eval-1 | Timings from `timing.nf`: one chromosome (chr20), single-threaded, one run at a time in shuffled order, with an anchor tool to compare sessions. | A controlled measurement on a shared machine; genome-wide runs are single measurements under varying load. Fixed costs weigh more on a small subset. |
| A-eval-3 | Truth: the T2T HG002 v1.1 assembly (maternal and paternal haplotypes) aligned to GRCh38 with `minimap2 -ax asm5 --secondary=no`; allele lengths per catalog locus as in the paper's `assembly_concordance.py` (contigs with MAPQ >= 5 spanning the locus, all must agree; diploid loci need both haplotypes); the length of the allele *sequence* is used, as in the paper's script, so an insertion just upstream of the locus is not counted. | The paper only says "asm5"; the other options are not given. Details in `prepare/prepare_truth.nf`. |
| A-eval-4 | All metrics are computed on allele **lengths** for every tool. Where a tool gives no length field, it is derived: STRdust 0.16 `QUICKREF` records (GT 0\|0, no lengths) count as the reference length; vamos' `.fixed.vcf` has a REF one base shorter than the catalog interval, so the ALT sequence length is used; mahi-mahi writes one value for a homozygous call; a call with one allele missing counts as no call (as in the paper's script). On chrX and chrY of an XY sample only the first allele of every tool counts (the paper's rule), so inquiSTR's `200,NaN` is a valid haploid call. A symbolic `<DEL>` or `*` allele is an empty allele (length 0), as in the paper. STRdust `QUICKREF` records are ordinary 0/0 calls (a shortcut the developer confirms, not a flag). Records with flags (STRdust CLUSTERFAILURE, mahi-mahi filters) are used as calls, and the call rate without them is reported next to it. Open: for vamos loci called 0/1 or 0/0 the reference allele is taken as the catalog length; the assembly truth will show if cat-1 fits better (about 0.8% of vamos loci). | inquiSTR and straglr report lengths only, so one length-based path is needed for all. | 
| A-eval-2 | Results are reported by motif-length class (1–6 bp and > 6 bp). | The catalog is a stratified sample of isolated loci with about 1,000 loci per motif length; most loci have motifs > 6 bp, which not every tool is designed for. |

## Not changed
Straglr 1.5.5, LongTR 1.2, STRkit 0.24.2 and 0.25.0, ATaRVa 0.5.0/0.7.1 (apart from the above) run with the
commands of the original workflow. Straglr's memory use (peak 117 GB here, up to ~70 GB in the paper) is a
measurement, not an adaptation.

### A-inquistr-6: diagnostic run with explicit `--minlen 2` (inquiSTR 0.30.0)
0.30.0 made `--minlen` inclusive, so the default (1) now counts 1 bp indels, which older versions dropped (effective 2).
Our default run uses no `--minlen`. A diagnostic set (`-profile local,inquistr_minlen2`, version label `0.30.0-minlen2`) passes `--minlen 2`
to test whether this explains the lower accuracy of 0.30.0. Not a release result; reported separately.

### A-pathogenic-1: resumable curl download
prepare_pathogenic.nf staged the ENA FASTQs through Nextflow's URL staging, which failed on a truncated transfer (171 MB of 6.8 GB) without resuming.
Replaced by a `download` process (host curl, `-C -` resume, up to 30 attempts, max 4 parallel) with the same MD5 check. Data and alignment unchanged.

### A-pathogenic-2: per-sample grouping with groupKey, two alignments at once
A plain groupTuple waited for all 31 downloads before the first alignment. groupKey(sample, number of FASTQs) lets a sample align as soon as
its own files are in; alignments run two at a time (maxForks 2, 2 x 16 threads). Data and commands unchanged.

### A-pathogenic-3: LongTR read-group flags in default mode for the pathogenic panel
Our pathogenic CRAMs (minimap2 with `-R @RG\tID:S\tSM:S`) have no LB tag, and LongTR 1.2 stops on that ("RG in BAM/CRAM header is lacking the LB tag").
The paper's pathogenic workflows (`run_benchmarking_deveson*.nf`) always pass `--bam-samps S --bam-libs S`. `--longtr_rg true` does the same in default mode
(sensitive mode always passed them). HG002 default commands are unchanged.

### A-eval-1: sequence-level metrics (our own implementation)
The paper's `assembly_concordance.py` compares sequences only for six tools and by its own flank handling. We implement the sequence level in
`evaluate/` so that every tool goes through one code path and the numbers sit beside the length metrics: (1) truth sequences come from the same
`cooper` call as the truth lengths (assembly contigs aligned with MAPQ >= 5 that span the locus, agreeing contigs only); (2) a called allele
is cut to the catalog interval by removing the same number of flank bases from both ends of ALT as REF has beyond the interval; this is only done when REF spans the
interval and ALT carries the same flank bases as REF, otherwise the allele has no sequence (reported as `n_seq_unavailable`, counted as wrong in
`seq_exact_of_truth_loci`); vamos' ALT is taken whole and its reference allele is the fixed REF, used only when REF has the length of the catalog interval (fix-vcf.py fetches exactly that interval for both POS conventions; since A-vamos-4 this holds for 3.0.x and 3.1.x; before it, 88% of vamos truth loci had no sequence); (3) edit distance is Levenshtein (Myers bit-parallel,
no dependency), with the diploid haplotypes paired by the smaller total distance; (4) loci without a call count as wrong in `seq_exact_of_truth_loci`;
(5) inquiSTR, mahi-mahi and straglr have no sequences: not applicable, never zero.

### A-pathogenic-4: records that start in the flank (extract_pathogenic.py --overlap)
The authors' `extract_pathogenic.py` keeps a VCF record only if its POS lies within the locus +-1 bp. LongTR and STRkit start REF with flanking bases
(POS up to about 13 bp upstream), so their records at pathogenic loci were dropped (16 of the 20 loci we first listed as "not called"; the records are in our
VCFs). `--overlap` (default off, the authors' rule unchanged) keeps every record whose REF overlaps the locus. Allele lengths are still the lengths of the
REF/ALT strings, as in the authors' script (they include the flank bases of such tools).

### A-pathogenic-5: inquiSTR and mahi-mahi lengths for the pathogenic panel (extract_pathogenic_lengths.py)
The authors' script takes allele lengths from REF/ALT, which inquiSTR (REF `N`, ALT `<STR>`) and mahi-mahi (symbolic ALT) do not carry. `scripts/extract_pathogenic_lengths.py`
takes them from FORMAT/FRB (inquiSTR) and FORMAT/BPCN (mahi-mahi; one value for a homozygous call, as in evaluate/calls.py), selects the record that overlaps the
sample's known-expansion locus (as A-pathogenic-4) and writes the same columns, with NA sequences. mahi-mahi records with a filter (LowDepth, MotifBias) are used as
calls and the filter is written in the last column. There are no published rows for these tools: only the comparison with the molecular sizes is possible.

### A-pathogenic-6: the panel is genotyped on CRAMs cut to the disease loci, with a disease-locus catalog
The 27 CRAMs of the panel are whole sequencing runs (adaptive sampling, mostly off-target reads: about 12 GB each, 330 GB together) and the paper's workflow genotypes all
43,009 catalog loci on them, although the panel results only use the 75 STRchive disease loci. Here (`prepare/subset_pathogenic.nf`) every CRAM is cut to the alignments that overlap a
disease locus or 50 kb on each side (72 merged regions, 7.2 Mb), and the tools genotype only the 75 disease loci (`catalogs/pathogenic-loci.*`, the rows of the benchmark
catalog that overlap the STRchive v2.15.0 loci, made by `scripts/make_pathogenic_catalog.py`; all 75 loci are in the benchmark catalog, in every tool's format). The 50 kb flank lets
reads that span a long expansion be kept whole. Effect: a rerun per tool version takes minutes instead of about 14 h per mode, and the panel needs a few GB instead of 330 GB. Checked
against the whole-CRAM, full-catalog results of the same tool versions per sample and tool: see the run log of 2026-12-01 (docs of the planning repo) for the comparison. Risk: a tool that
uses read-wide statistics could change with the read set; the comparison is the test for that.

Known limits of A-eval-1 (open): `*` alleles are read as an empty repeat although they mean an upstream deletion; the 25 catalog loci in the pseudo-autosomal
regions of chrX are scored as haploid against the maternal allele, as in the paper's script; `cooper` chooses the most common spanning sequence (ties arbitrary).

### A-vamos-4: vamos 3.1.x writes a 1-based POS; fix-vcf.py needs `--pos-base 1`
The paper's `fix-vcf.py` fetches the REF from the position `POS + 1`, which is right for vamos 3.0.x (POS is the 0-based catalog start) but, for 3.1.x (POS is the
1-based start), makes the REF one base short in every record (42,793 of 42,793 in our HG002 3.1.1 output; 3.0.5: 0 of 42,048). Evidence that vamos' allele
sequences cover the full catalog interval in both versions: an allele equals the reference interval at 886 of 976 (3.0.5) and 900 of 991 (3.1.1) chr20 loci, and
a one-base-short window in 4 and 5. Consequence: in the 3.1.1 fixed VCFs only 347 records have an allele 0 (3.0.5: 37,508), as an allele equal to the short REF
is converted and the rest stay as ALT. The script now has `--pos-base` (default 0, the original behaviour); `conf/versions_current.config` sets `pos_base: 1`
for 3.1.1. The existing 3.1.1 HG002 results were made without it; `evaluate/calls.py` scores a reference allele of vamos by the length of the REF string, which
lowered the 3.1.1 numbers (exact over all truth loci 95.8 to 95.6 %, STR class 87.9 to 86.6 %). The vamos_fix step is to be rerun with the fix (needs the server).

### A-atarva-1: ATaRVa 0.10.0 renamed `--format` to `--aln-format`
- **What:** `lib/TrCommands.groovy` passes `--aln-format cram` to ATaRVa 0.8 and later and `--format cram` to older versions. The release notes of 0.10.0 do not mention the rename; it is visible in `atarva genotype --help` of the 0.10.0 image (`--aln-format <STR>  alignment format [bam | cram]`; 0.7.1: `--format`). The option does the same (names the format of the input alignment), so this only keeps the same command working.
- **Install:** 0.10.0 is a GitHub release only (tag v0.10.0, commit ee061b3; not on PyPI, no bioconda package). The image is built from that commit (`containers/atarva`, build arg `ATARVA_COMMIT`), dependencies resolved as of the day after the release.
- **Effect:** none on the calls; without it every ATaRVa >= 0.8 run stops with an unrecognized-argument error.

### A-eval-2: removed the evaluation step of main.nf (`--truth`)
- **What:** `main.nf` no longer has `--truth`, `--truth_seq`, `--truth_sample`, `--eval_container` or the process `evaluate_calls` (added 2026-11-28). Evaluation is `evaluate/evaluate.nf` only.
- **Why:** the step was never used for a published result (all evaluations came from `evaluate.nf`) and failed on its first real run: the staged file name already carried the `toolout/` prefix (`toolout/toolout/<vcf>`). Nothing needs it, so it was removed instead of repaired.
- **Effect:** none on any result. `evaluate/evaluate.py`'s `--vcf/--tool/--version` mode stays (it is a valid way to evaluate a single VCF from the command line).

### A-tandemtwister-1: reading TandemTwister's VCF (0.3.0 convention)
- **What:** `evaluate/calls.py` `_read_tandemtwister` reads ID `chr:start-end`, REF with one anchor base before the catalog interval, and GT into REF + ALT (ALT lists only alleles that differ from REF; `.` for a homozygous reference call). The anchor base is removed from every allele. FILTER other than PASS or a missing GT is a no-call; chrX/chrY of an XY sample use the first allele.
- **Why:** this is the layout of 0.3.0 (release notes: before, a heterozygous call with a reference allele pointed GT to the wrong ALT). VCFs of 0.1.0 and 0.2.0 are not read correctly by this reader.
- **Effect:** none on the tool's calls.

### A-tandemtwister-2: motifs in the orientation of the reference
- **What:** `scripts/tandemtwister_motifs.py` writes the motif file for TandemTwister: each catalog motif is replaced by its reverse complement when the reference interval holds more k-mers of the rotations of the reverse complement than of the motif.
- **Why:** TandemTwister searches only the forward strand of the reference; a 1-3 bp motif that is not found in the reference orientation gives no path and no VCF record (author's answer, Lionward/tandemtwister#16). The catalog's motif strand is arbitrary (about half of the 43,009 motifs are flipped).
- **Effect:** none on the catalog or the truth; only the input motifs of this tool change. The run with the unoriented motifs (0.2.0, 83.2 % called) is superseded.

### A-treat-3: TREAT 2.0.0 in the workflow (own image, CRAM read directly, default settings)
- **What:** `treat` is a tool of `main.nf` (process `treat`, `TrCommands.script('treat')`): `TREAT.py assembly -b <catalog> -i <CRAM> -o <sample>.treat -r <ref> -t <cpus> -n <sample>`, default settings (otter assembler, `-wAss` 20, which `evaluate/calls.py` assumes: A-treat-1). The catalog is `<catalog>.treat.bed` (chrom, start, end, ID: `cut -f1,2,3,5` of the STRdust BED; `scripts/make_catalogs_from_bed.py` writes it). No `-p`: chrX/chrY of an XY sample are handled by the evaluation, as for TandemTwister.
- **Image:** TREAT publishes no image. `containers/treat/Dockerfile` follows the Dockerfile of the release tag (v2.0.0, 2fe3635; Debian 11 from archive.debian.org, samtools 1.22.1 from source because Debian's 1.11 cannot read CRAM 3.1) but pins what upstream leaves floating: otter (development branch) at 99e49f4 and TRF at 355c1f9, the commits of the image used for the first benchmark run (2026-12-15). Built by the containers workflow as `ghcr.io/<owner>/treat:<version>`.
- **Input:** the original stage B CRAM (3.1), read directly. TREAT 2.0.0 extracts the reads of the catalog loci into temporary BAMs (it does not use samtools' multi-region iterator, which drops reads from a CRAM: holstegelab/TREAT#8) and removes them afterwards. The temporary BAMs are in the task directory (size on the 43k catalog: see the run log).
- **Effect:** none on the calls; the first run (2026-12-15) used the same image, built locally, and `apptainer exec ... TREAT.py` instead of Nextflow.
