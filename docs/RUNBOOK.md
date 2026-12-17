# Runbook: keeping the benchmark current

For whoever runs the benchmark (a person or an agent on the server). Everything below is a command in this repository; nothing depends on a laptop.
Why things are done this way is in [ADAPTATIONS.md](ADAPTATIONS.md) (deviations from the tools' own documentation), [COMMANDS.md](COMMANDS.md) (what each tool is run with) and
[FORK.md](FORK.md). The shared-server limits apply: at most about half the machine (40 of 80 cores), one launch at a time, previews first.

## 0. Scope of the work
Reads: `inputs/` (CRAMs, truth), this checkout. Writes: the results folder (`<results>/default|sensitive/<tool>/<version>/`, `evaluation/`, `inputs/`, `runs/`, `timing/`), the checkout
(only `conf/` and docs for a release), nothing else. Network: GitHub, PyPI and the container registries (ghcr.io, quay.io, community.wave.seqera.io), and the NCBI/ENA download of the pathogenic panel.
Nothing is published from here: the public report is generated as JSON and the website is updated by a person.

## 1. When to run something
A tool is rerun when its **major or minor** version differs from the one last benchmarked (`conf/versions_current.config`); patch releases are not rerun (exceptions are written down
as adaptations, for example A-strdust-3). The versions last benchmarked are the ones in that file. For each tool, check the latest release (GitHub releases, PyPI, bioconda; the sources are
in the `container:` lines of the file) and compare.

New tool or new major/minor: continue below. Nothing new: stop.

## 2. Prepare the new version
1. Edit the tool's line in `conf/versions_current.config` (version, container). Tools without a bioconda image (ATaRVa, inquiSTR, STRdust, mahi-mahi) get an own image: add the version to the
   matrix of `.github/workflows/containers.yml` with the sha256 of the release asset; the workflow builds, verifies and pushes it.
2. Read the tool's changelog for changes of command line or output. A changed option or output format is an adaptation: change `lib/TrCommands.groovy`, document it in `ADAPTATIONS.md` (id, what, why,
   evidence, effect) and `COMMANDS.md`. If the command is not the tool's documented default, say why.
3. Smoke test on a small input before anything big: the full catalog is too big for that; use the chr20 timing subset
   (`timing.nf`, one replicate) or a 100-locus catalog. The task must produce a non-empty VCF with records; the decode check turns a silent empty output into an error. **Stop** if it fails and write down why.
4. Commit and push `conf/` and docs. The checkout on the server is updated by `git pull` (no run may be active).

## 3. HG002, both modes
```
nextflow run main.nf -profile local,current -c conf/local/<site>.config --list <results>/inputs/giab_sup.samples.list --tools <tool>[,<tool2>] [--mode sensitive]
```
- A separate run directory per launch, no `-resume` across `--mode` or tool changes (a resume across them takes everything from the cache).
- Preview first (`-preview`); the job count should equal samples x tools.
- Never name an output like an input file (Nextflow stages inputs as symlinks; an equal name truncates the original): see `prepare/subset_process.nf` for how the one place that needed it is guarded.
- Defaults: 1 thread per task as in the paper; `--threads N` only for a tool whose timing is not part of the claim being made, and say so.
Then evaluate: `nextflow run evaluate/evaluate.nf -c nextflow.config -profile local -c conf/local/<site>.config --results <results> --evaldir <results>/evaluation --truth <results>/inputs/truth/HG002.truth.tsv --truth_seq <results>/inputs/truth/HG002.truth.seq.tsv`
(in a new run directory without `-resume`; a resume does not notice changed result folders).

## 4. The pathogenic panel (27 samples, ONT R9 adaptive sampling; a separate, non-comparable data set)
Inputs: `prepare/prepare_pathogenic.nf` downloads and aligns the samples and writes CRAMs cut to the disease loci +- 50 kb (`<results>/inputs/pathogenic_subset/`, list `inputs/pathogenic_subset.samples.list`);
the full CRAMs are not kept (the whole-genome CRAMs of 27 samples are far larger). Run it only if the subset is missing.
```
nextflow run main.nf -profile local,current -c conf/local/<site>.config --catalog pathogenic-loci --haplotagged false --list <results>/inputs/pathogenic_subset.samples.list \
    --tools <tool> --outdir <results>/pathogenic_subset [--mode sensitive]
python scripts/pathogenic_summary.py --results <results>/pathogenic_subset --bed catalogs/STRchive-disease-loci-v2.15.0.hg38.general.bed \
    --metadata scripts/metadata_pathogenic_sciadv.abm5386.tsv --out <results>/pathogenic_summary.json
```
`pathogenic_summary.py` extracts the known-expansion locus of every sample for every tool of the current version set, counts a locus without a call as wrong (the same 27 loci and 41 molecular allele sizes
are the denominator for every tool), and writes aggregates only. A tool that wrote VCFs but no record at any panel locus gets a row with 0 genotypes; check why before publishing (a read-group or
catalog problem looks the same as a failure of the tool). Rerun only the new tool; the other tools' folders stay. Expected: the same panel is used by every version, so rows of different versions are comparable.

## 5. Timing and determinism
Timing is the one step that needs a quiet machine: `timing.nf`, chr20, 3 shuffled replicates, one tool per task, performance profile, with the anchor tool (LongTR 1.2) in every session to show that
sessions are comparable. A version without timing, or without a determinism result, has no point on the dashboard: the report is not published with a missing data point. Hardware that is shared at the
moment (load from other users) invalidates the session: check `uptime` and the load log first.

## 6. Report
Collect the aggregate inputs of the report in one folder (planning repo: `report_inputs/<report-id>/`: `eval/`, `giab/`, `timing/`, `determinism.json`, `pathogenic.json`) with a `manifest.json` that names them (format: the docstring of `scripts/build_report.py`), then:
```
python3 scripts/build_report.py report_inputs/<report-id>/manifest.json <report>.json
```
The builder runs `export_report.py --check-complete` and refuses to write the report when a tool version lacks a data point: HG002 metrics, a timing, a determinism result and a default-mode panel row for every
version, and GIAB rows for the newest version of every non-legacy tool. A gap that is accepted on purpose is listed in the manifest's `exceptions` with a reason. Push the fork first (the page links to the commit that is shown).
Before it goes anywhere: (a) the check passes; (b) no accuracy or call rate dropped by more than
2 points compared with the previous version of the same tool without an explanation in the changelog or a bug found (look first for a bug of ours: an empty output, a catalog mismatch); (c) numbers in
the text of the posts and the methods page still match. Then give the report to a person to publish.

## 7. Record keeping
Every launch, result and decision goes in the planning log the same day; adaptations in `ADAPTATIONS.md`. A tool developer who would run their tool differently opens an issue (DEVELOPERS.md); that is how
we learn about settings, not a step of the routine. Tools that are our maintainer's own (STRdust, inquiSTR) follow exactly the same rules and are marked as such in the report.

## 8. Stop and ask a person when
- the smoke test fails, or a result looks like a bug in our code rather than the tool;
- an adaptation is needed that changes how a tool is run;
- a run would exceed the core budget or the disk limit;
- anything would be deleted that is not an intermediate of our own runs (`work/`, run caches).

## 9. Automated follow-up (stage 1 and 2)
- **Stage 1** (public, GitHub Actions in the fork, Saturdays 02:17 UTC): `scripts/release_check.py` writes `status/release_check.json` (one file, committed only when it changed). Rule: rerun when the major or minor version changed.
- **Stage 2** (analysis server, plain script, no agent): `scripts/auto_followup.py`, run weekly from cron through `scripts/auto_followup_cron.sh` (suggested: Saturday 05:20). For every tool marked `rerun` it resolves the container,
  runs smoke test, HG002 (+ `evaluate.nf`), the panel in both modes, the GIAB Tier 1 set (+ its evaluation with `evaluate.py`, on the server), the panel summary and the gates of section 6 against the latest published report, and writes `<results>/auto/<tool>-<version>/status.json`
  (`running | blocked | failed | gate_flagged | passed_needs_timing`). It stops at the first problem, deletes nothing, pushes nothing. Limits: 16 cores, nice 10, one run at a time, skipped when the load is above 40 or a Nextflow run of ours is active.
- **New tool:** `auto_followup.py --new-tool T` runs the same chain for a tool that was never benchmarked (its line is already in `conf/versions_current.config`, its entry in `tools.json`): no baseline, so the gates are a sanity check only (at least half of the loci called in both datasets and in the panel); then it waits for a person like any rerun. Missing GIAB catalogs of the tool are made from the STRdust-format BED.
- **After a stop:** fix the cause (in the fork, then `scripts/sync_server.sh`; never while a run is active), then `auto_followup.py --tool T --restart` (moves the run-local code copy and unfinished steps aside). A `blocked` tool is retried by the next run on its own.
- **Laptop:** `tr_status_pull.py` (planning repo, `laptop_automation/`) reads both status sources daily, notifies and makes one Todoist task per tool-version that needs a person. Timing and determinism (section 5), report review and deploy stay manual.
- The driver's code is the checkout on the server: after every change to `scripts/auto_followup.py`, `main.nf` or `conf/` sync it, otherwise the cron job runs old code.

## 10. Adding a tool
The tool list lives in one place, `tools.json` (fields: see its `_doc` key); Python and Nextflow derive their lists from it, and `evaluate/tests/test_registry.py` names what is still missing. What a new tool still needs:
1. **Release source and license.** Read the license (a repository without one: ask, as for TREAT, holstegelab/TREAT#16, before publishing an image). Fill `release` in `tools.json`, so the weekly check watches it.
2. **Catalog.** `scripts/make_catalogs_from_bed.py` writes `catalogs/<catalog>.<suffix>` for the benchmark catalog and the pathogenic ones (add the format there if it is new).
3. **Code, three places:** the process and its call in `main.nf`; `output()` and `script()` in `lib/TrCommands.groovy`; a reader branch in `evaluate/calls.py` when the VCF layout is new (a new `locus_key` rule goes into `KEY_RULES`).
4. **Registry entry** in `tools.json`, the line in `conf/versions_current.config`, and for an own image `containers/<tool>/` + a job with the `inputs.only == '<tool>'` condition in `containers.yml`. Publish with `gh workflow run containers.yml -f only=<tool>` (a plain push rebuilds every image).
5. `python3 evaluate/tests/test_registry.py` and `python3 evaluate/tests/test_evaluate.py` pass.
6. **Pre-flight:** `scripts/check_new_tool.py --tool T --runtime docker|apptainer` (the image has `ps`, `bash`, ...), then a chr20 `timing.nf --reps 2 --tools T`, then `check_new_tool.py --tool T --calls-dir <timing>/calls` (the records match the catalog and the replicates agree).
7. **First run on the server:** sync the fork, then `auto_followup.py --new-tool T` (smoke, HG002, panel, GIAB, evaluations and a sanity gate; nothing to do by hand between the steps).
8. Laptop timing and determinism (section 5), then `scripts/build_report.py` (section 6), review and deploy.
