# Timepoint DMR (TEST process)

Differentially methylated regions (DMRs) of each tumor against a baseline tumor of the same patient, for example
S4 vs S1 and S6 vs S1. Process id `process-intgenomicslab-timepoint-dmr-dev-test`, a child of
`process-intgenomicslab-lrsomatic-dev-test` (`community/lrsomatic-dev/0.1`) and of
`process-intgenomicslab-lrsomatic-1-2-0` (`community/lrsomatic/1.2.0`).

Status: **TEST process, registered in BTC-GBM-Development.** The pinned fork commit `432dfa8` has run the same
comparison (S6 vs S1) twice on Cirro on 2026-11-30: from two dev-test results (run d1e6e3b2) and with the S1 result of
the lrsomatic 1.2.0 process (run bbd71250). Design: `docs/superpowers/specs/2026-11-25-timepoint-dmr-design.md`; plan:
`docs/superpowers/plans/2026-11-25-timepoint-dmr.md`.

## How it works

1. You select the finished lrsomatic-dev or 1.2.0 result datasets (one or several) and type the **baseline sample**, the full
   sample name of the earliest timepoint (for example `P4_tumor_full`).
2. `preprocess.py` keeps each sample's whole-sample tumor bedMethyl
   (`data/<sample>/methylation/tumor/modkit_pileup/<sample>.bed.gz` or `<sample>_combined.bed.gz`; never `_hp1`, `_hp2`
   or anything under `normal/`) and writes `config/comparisons.csv`: one row per sample other than the baseline,
   `comparison,treatment_name,treatment_bed,control_name,control_bed`, with the later sample as treatment.
3. `timepoint_dmr.nf` (in the lrsomatic fork) runs the dev branch's DMR modules on each row: it checks the pileup for
   5hmC, indexes both files, keeps the CpG islands covered in both, runs `modkit dmr pair` (baseline `-a`, later
   sample `-b`) and adds the nearest gene.
4. Output per comparison: `data/<sample>_vs_<baseline>/dmr/<sample>_vs_<baseline>.nearestGene.bed` and a `.log`.
   The BED has no header. Columns 7-8 (counts, total) and 11 (percent per code) are the **baseline**; 9-10 and 12 are
   the **later sample**; 13 and 14 are their fractions modified (5mC and 5hmC together); column 15, the effect size, is
   later minus baseline, so **positive means more methylation at the later timepoint**. Column 16, Cohen's h, has the
   same sign as column 15. Columns 17-18, its low and high bounds, **do not carry the sign**: they bracket the size of h
   (low <= |h| <= high). Output made with fork commit `8eb8226` or earlier (runs b0de5f81 and c2714e50) has the two
   samples, and so the sign of columns 15 and 16, the other way round.

## What must be true of the source runs

- Launched with **Phased methylation pileup** ticked and **Skip DMR calling** not ticked (or with `--modkit_args` including 5hmC): lrsomatic adds 5hmC to the pileup only then. `modkit dmr pair` rejects
  rows with other modifications, and SUP basecalls also call 5hmC. The pipeline stops with a clear message otherwise.
- Launched with the lrsomatic-dev or the lrsomatic 1.2.0 test process. Runs of the 1.0 process only request 5mC.
- The samples belong to the same patient. **This is not checked**: the registered `patient` metadata is linked to the
  input BAM datasets, not to lrsomatic's output datasets, so this process cannot see it.

## Verified on Cirro

With the pinned commit `432dfa8` (run d1e6e3b2, 27,988 CpG islands):

- The baseline is sample `a` and the later sample is `b`: 200 chr1 islands recounted from the two source pileups match
  columns 7-10 exactly.
- Column 15 is column 14 minus column 13 in every row (within rounding). Columns 15 and 16 are the exact negatives of
  the b0de5f81 values, and columns 17-18 are unchanged.
- Both parents' results are accepted in one run (run bbd71250: baseline from the 1.2.0 run 6f25f783, later sample from
  the dev-test run 31861070). The BED is byte-identical to that of d1e6e3b2, and 200 chr1 islands recounted from the two
  source pileups match the baseline columns and the later-sample columns exactly. 6f25f783 had reused its pileup from
  the dev-test run edb1f3f9, so identical output was expected.

With the earlier commit `8eb8226` (run b0de5f81):

- The preprocess step sees the parent runs' pileups and their paths through `ds.input_files()` (`ds.files` did not list
  them, run 537920f0).
- Cirro accepts the entry point `timepoint_dmr.nf`, on Nextflow 26.04.6.
- The fasta is read from the iGenomes S3 bucket and indexed in the run.
- `modkit dmr pair` works on the whole-sample pileups with 5hmC.

## Not verified

- More than one comparison in one run on Cirro (an nf-test covers two).

## Registering and updating (each step needs the user's approval)

The process is registered, so a change needs the pushes below and then the Cirro SDK, with
`pid = "process-intgenomicslab-timepoint-dmr-dev-test"`:

- Files that a sync reads from this folder (for example `preprocess.py` or `process-compute.config`):
  `CirroApi().processes.sync_custom_process(pid)`.
- A new pinned fork commit in `process-definition.json`: **a sync does not apply it**, even though it reports
  `SUCCESSFUL` with the new config commit (run c2714e50 ran the old pin). Call
  `CirroApi().processes.update_custom_process(pid, build_request(PROJECT_ID, "community/timepoint-dmr/0.1"))`
  (`build_request` is in `docs/registration/register_lrsomatic.py`), then sync. Read `processes.get(pid).pipeline_code`
  back: the update call raises on HTTP 400, 403 and 404 only. After a run, `PW_WORKFLOW_VERSION` in its log is the
  commit that ran. The parent processes, entry point, Nextflow version and file mapping rules are stored in the same
  process record: adding a parent worked this way on 2026-11-30; expect the same for the others (not tried).

First registration:

```
python -u docs/registration/register_lrsomatic.py --project PROJECT_ID --folder community/timepoint-dmr/0.1            # dry run
python -u docs/registration/register_lrsomatic.py --project PROJECT_ID --folder community/timepoint-dmr/0.1 --create   # register and sync
```

The sync reads both from GitHub, so push first (the user runs these; a hook blocks pushing from Claude):

```
git -C /net/bmc-lab3/data/bcc/yannvrb/GBM_TeamLab/Cirro_LRsomatic/lrsomatic-fork push yannvrb timepoint-dmr
git push origin master:main        # in this repository
```

Both parent processes (`community/lrsomatic-dev/0.1` and `community/lrsomatic/1.2.0`) must be registered before this
one lists them, each with its pinned fork branch (`cirro-dev` and `cirro-1.2.0`) published first.

## Tests

- Config repo: `python -m pytest tests -q` (preprocess logic, process folder, output rules).
- Fork, `modules/local/dmr/check_modifications/tests/check_modifications.test.sh`: plain bash, four pileup cases.
- Fork, `subworkflows/local/timepoint_dmr/tests/main.nf.test`: four nf-tests that run the real chain on the public
  nanopore BAM (containers), on a compute node (never the login node), with Nextflow 26.04.6, Java 21,
  Singularity 3.10.4 and **nf-test 0.9.5** (0.9.0 generates `MODULE(*input)`, which Nextflow 26's parser rejects). The
  runner used was `Cirro_LRsomatic/run_nftest.sh <test> --profile test,singularity` under
  `srun -p bcc -n 1 -c 2 --mem 16G`.
- `nextflow run . -main-script timepoint_dmr.nf -profile singularity -stub-run --comparisons <csv> --outdir <dir>` runs the
  entry script; stubs write empty region files, so it ends with the error "no CpG island is covered in both samples of <comparison>" (by design) after the check, indexing and regions steps ran.
