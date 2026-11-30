# Timepoint DMR (TEST process)

Differentially methylated regions (DMRs) of each tumor against a baseline tumor of the same patient, for example
S4 vs S1 and S6 vs S1. Process id `process-intgenomicslab-timepoint-dmr-dev-test`, a child of
`process-intgenomicslab-lrsomatic-dev-test` (`community/lrsomatic-dev/0.1`).

Status: **TEST process, registered in BTC-GBM-Development.** One comparison has run on Cirro (S6 vs S1, run b0de5f81,
2026-11-29, fork commit `8eb8226`). The pinned commit `432dfa8`, which swaps the two modkit inputs, has not run on
Cirro yet. Design: `docs/superpowers/specs/2026-11-25-timepoint-dmr-design.md`; plan:
`docs/superpowers/plans/2026-11-25-timepoint-dmr.md`.

## How it works

1. You select the finished lrsomatic-dev result datasets (one or several) and type the **baseline sample**, the full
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
   later minus baseline, so **positive means more methylation at the later timepoint**. Output made with fork commit
   `8eb8226` or earlier (run b0de5f81) has the two samples, and so the sign, the other way round.

## What must be true of the source runs

- Launched with **Phased methylation pileup** ticked and **Skip DMR calling** not ticked (or with `--modkit_args` including 5hmC): lrsomatic adds 5hmC to the pileup only then. `modkit dmr pair` rejects
  rows with other modifications, and SUP basecalls also call 5hmC. The pipeline stops with a clear message otherwise.
- Launched with the lrsomatic-dev test process. 1.0 runs only request 5mC.
- The samples belong to the same patient. **This is not checked**: the registered `patient` metadata is linked to the
  input BAM datasets, not to lrsomatic's output datasets, so this process cannot see it.

## Verified on Cirro (run b0de5f81, fork commit `8eb8226`)

- The preprocess step sees the parent runs' pileups and their paths through `ds.input_files()` (`ds.files` did not list
  them, run 537920f0).
- Cirro accepts the entry point `timepoint_dmr.nf`, on Nextflow 26.04.6.
- The fasta is read from the iGenomes S3 bucket and indexed in the run.
- `modkit dmr pair` works on the whole-sample pileups with 5hmC.

## Not verified

- The current pin on Cirro (the input order is covered by an nf-test only).
- More than one comparison in one run on Cirro (an nf-test covers two).

## Registering and updating (each step needs the user's approval)

The process is registered, so a change only needs the pushes below and then a re-sync with the Cirro SDK:
`CirroApi().processes.sync_custom_process("process-intgenomicslab-timepoint-dmr-dev-test")`. First registration:

```
python -u docs/registration/register_lrsomatic.py --project PROJECT_ID --folder community/timepoint-dmr/0.1            # dry run
python -u docs/registration/register_lrsomatic.py --project PROJECT_ID --folder community/timepoint-dmr/0.1 --create   # register and sync
```

The sync reads both from GitHub, so push first (the user runs these; a hook blocks pushing from Claude):

```
git -C /net/bmc-lab3/data/bcc/yannvrb/GBM_TeamLab/Cirro_LRsomatic/lrsomatic-fork push yannvrb timepoint-dmr
git push origin master:main        # in this repository
```

`community/lrsomatic-dev/0.1` (the parent process) must be registered, and its pinned fork branch `cirro-dev` pushed
(`git push yannvrb cirro-dev` in the fork), before this one.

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
