# LRsomatic 1.2.0 (TEST process)

The released `1.2.0` of IntGenomicsLab/lrsomatic on Cirro, next to `community/lrsomatic/1.0` and
`community/lrsomatic-dev/0.1`, which are left alone. Process id `process-intgenomicslab-lrsomatic-1-2-0`.

Status: **TEST process, not yet registered, not run on Cirro.** Design:
`docs/superpowers/specs/2026-11-30-lrsomatic-1.2.0-design.md`; plan:
`docs/superpowers/plans/2026-11-30-lrsomatic-1.2.0.md`.

## Pipeline

Fork branch `cirro-1.2.0` of `YannVRB/lrsomatic`, pinned at `d2c6ac8` (Nextflow 26.04.6): upstream tag `1.2.0` plus
three commits:

- map the HAC v4.3.0 basecall model to the Clair3 and ClairS models;
- fix a METAEXTRACT `awk` SIGPIPE;
- name CoRAL failures without crashing when no CoRAL task of the run succeeded.

## What differs from the dev-test process

| | dev test | 1.2.0 |
|---|---|---|
| Pipeline | `dev` at upstream `9c3402f` plus two patches | release `1.2.0` plus the three commits above |
| Report | | report 2.3.0 with HMF driver annotation (GRCh38), on by default |
| Form | | one more skip box, "Skip HMF driver annotation" |
| Compute config, `preprocess.py`, `process-output.json` | | identical (a test checks this) |

## Things to know

- **A CoRAL failure does not stop the run.** A reconstruction or cycle step that fails for good is named in a warning
  in the run log; that sample gets no ecDNA classification and the run completes with its report. This is shown by
  stub tests in the fork (`subworkflows/local/tests/ecdna.nf.test`, `tests/coral_failure.nf.test`); it has not
  happened in a Cirro run of this pin.
- **The HMF driver annotation downloads a bundle of about 5 MB** from `raw.githubusercontent.com` during the run.
  If the download fails, the whole run fails, not only the report. "Skip HMF driver annotation" turns it off.
- **Padfoot, ReConPlot and ShatterSeek are still skipped on Cirro:** the pipeline runs them only when
  `workflow.containerEngine` is set, and the `docker.enabled` line in the compute config does not set it.
- **The same crash pattern as the CoRAL one remains elsewhere** (SigProfiler matrices and ASCAT `segments_raw` in
  `workflows/lrsomatic.nf`, SAVANA `somatic_vcf` in `subworkflows/local/paired/paired_savana.nf`). From reading the
  code, each would crash a run in which that output was missing for every sample. Not seen, not tested.
- The dev-test README's notes on the phased methylation pileup for DMR, run-time downloads, unmeasured resources and
  optional steps that ignore their own failures apply here too.

## Registering (needs approval, not done)

```
python -u docs/registration/register_lrsomatic.py --project PROJECT_ID --folder community/lrsomatic/1.2.0            # dry run
python -u docs/registration/register_lrsomatic.py --project PROJECT_ID --folder community/lrsomatic/1.2.0 --create   # register and sync
```

The sync reads the pipeline and these files from GitHub, so the fork branch `cirro-1.2.0` and this repository's `main`
must be published there first (the user does this; the exact commands are in the plan, Task 5).

A later change of the pinned commit needs `update_custom_process`, not only a sync (see the timepoint DMR README).
