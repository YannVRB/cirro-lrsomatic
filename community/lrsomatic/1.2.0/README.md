# LRsomatic 1.2.0 (TEST process)

The released `1.2.0` of IntGenomicsLab/lrsomatic on Cirro, next to `community/lrsomatic/1.0` and
`community/lrsomatic-dev/0.1`, which are left alone. Process id `process-intgenomicslab-lrsomatic-1-2-0`.

Status: **TEST process, registered in BTC-GBM-Development; one validation run passed on 2026-11-30** (run 6f25f783, a
resume that computed 3 of its 79 tasks; see "Verified on Cirro"). Design:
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
- **Only the CoRAL warnings had this crash.** The pipeline's other `remainder: true` joins keep a value next to the
  sample metadata, and Nextflow fills a missing side with `null`. `-stub` runs of upstream `dev` (`dbccb9f`) completed
  with the DBS78 matrix or ASCAT's `segments_raw` missing from every sample, and with the SAVANA somatic VCF missing
  from every paired sample. An earlier version of this README wrongly said those would crash.
- The dev-test README's notes on the phased methylation pileup for DMR, run-time downloads, unmeasured resources and
  optional steps that ignore their own failures apply here too.

## Verified on Cirro

Registration (2026-11-30): synced at config commit `6afa9f7`; the record read back with the pin `d2c6ac8`, `main.nf`,
Nextflow 26.04.6, the two ingest parents, BTC-GBM-Development only, not tenant-wide.

Run 6f25f783 (2026-11-30): the P4 first-timepoint tumor/normal pair, with the inputs and parameters of dev-test run
edb1f3f9 plus the HMF annotation on, resumed from edb1f3f9.

- Completed about 20 minutes after launch; `PW_WORKFLOW_VERSION` was the pin.
- 79 tasks, all exit 0: 76 taken from edb1f3f9's cache (alignment included), 3 computed (`HMF_BUNDLE`,
  `LRSOMATICREPORT` with report 2.3.0, `MULTIQC`).
- The tumor report has an "HMF driver annotation" section; the report of edb1f3f9 has none.
- Padfoot and ReConPlot were skipped, as described above.
- Timepoint DMR accepts its results (run bbd71250, see `community/timepoint-dmr/0.1/README.md`).
- Resuming across processes worked. Resume only from a run launched with the task cache on: an earlier resume from a
  run with the cache disabled (edb1f3f9 from 6a568a0c) reused only 3 tasks.

## Not verified

- The 76 reused tasks have not been run by this pin on Cirro (their module code is the same as at the dev-test pin).
  No run of this process without a resume exists.
- A CoRAL failure on Cirro with this pin (stub tests only).
- Whether the findings in the HMF driver annotation are right: only the presence of the section was checked.
- A run with "Skip HMF driver annotation" ticked, and the form in the web page.
- Tumor-only samples.

## Registering and updating (each step needs the user's approval)

The process is registered, so a change needs this repository's `main` (and, for a new pin, the fork branch) published on
GitHub, then the Cirro SDK, with `pid = "process-intgenomicslab-lrsomatic-1-2-0"`:

- Files that a sync reads from this folder (form, input mapping, preprocess, compute config):
  `CirroApi().processes.sync_custom_process(pid)`.
- A new pinned fork commit or other fields of `process-definition.json`: `update_custom_process`, then sync, then read
  the record back (see the timepoint DMR README). A sync alone does not apply a new pin.

First registration was
`python -u docs/registration/register_lrsomatic.py --project PROJECT_ID --folder community/lrsomatic/1.2.0 --create`.
