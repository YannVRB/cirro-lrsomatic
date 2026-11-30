"""Checks for the lrsomatic 1.2.0 TEST process in community/lrsomatic/1.2.0.

It is the dev-test process on the 1.2.0 release, so most checks pin down that nothing else differs. The pipeline
files are read from the pinned commit in the fork checkout (git show <sha>:...); set LRSOMATIC_FORK to use another.
"""
import json
import os
import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
V120 = ROOT / "community" / "lrsomatic" / "1.2.0"
DEV = ROOT / "community" / "lrsomatic-dev" / "0.1"
FORK = Path(os.environ.get("LRSOMATIC_FORK", "/net/bmc-lab3/data/bcc/yannvrb/GBM_TeamLab/Cirro_LRsomatic/lrsomatic-fork"))
TAG = "41115d3290a4b8b5082515f19014cd23fafea32d"  # upstream 1.2.0


def load(folder, name):
    return json.loads((folder / name).read_text())


def fork_show(path):
    sha = load(V120, "process-definition.json")["code"]["version"]
    result = subprocess.run(["git", "-C", str(FORK), "show", f"{sha}:{path}"], capture_output=True, text=True)
    if result.returncode != 0:
        pytest.skip(f"{sha} is not in the fork checkout {FORK}: {result.stderr.strip()}")
    return result.stdout


def schema_properties():
    schema = json.loads(fork_show("nextflow_schema.json"))
    props = dict(schema.get("properties", {}))
    for group in schema.get("$defs", schema.get("definitions", {})).values():
        props.update(group.get("properties", {}))
    return props


def config_code(folder):
    text = (folder / "process-compute.config").read_text()
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    lines = (re.sub(r"//.*$", "", line).rstrip() for line in text.splitlines())
    return "\n".join(line for line in lines if line.strip())


def test_definition_differs_from_dev_test_only_where_intended():
    new, dev = load(V120, "process-definition.json"), load(DEV, "process-definition.json")
    assert new["id"] == "process-intgenomicslab-lrsomatic-1-2-0"
    assert new["name"].endswith("(LRsomatic 1.2.0, test)")
    assert new["desc"].startswith("TEST: lrsomatic 1.2.0")
    assert {k for k in set(new) | set(dev) if new.get(k) != dev.get(k)} == {"id", "name", "desc", "code"}
    assert new["code"] == dict(dev["code"], version=new["code"]["version"])
    assert re.fullmatch(r"[0-9a-f]{40}", new["code"]["version"])
    assert new["code"]["executorVersion"] == "26.04.6" and new["code"]["script"] == "main.nf"
    assert new["parentProcessIds"] == ["ingest_aligned_bam", "ingest_unaligned_bam"]


def test_pin_is_the_release_plus_our_fixes():
    manifest = fork_show("nextflow.config")  # skips when the pin is not in the checkout
    sha = load(V120, "process-definition.json")["code"]["version"]
    assert subprocess.run(["git", "-C", str(FORK), "merge-base", "--is-ancestor", TAG, sha]).returncode == 0
    assert re.search(r"version\s*=\s*'1\.2\.0'", manifest)
    assert fork_show("subworkflows/local/ecdna/main.nf").count("row instanceof Map ? [row, null] : row") == 2
    assert "hac@v4.3.0" in fork_show("workflows/lrsomatic.nf")
    assert "&& !found {print" in fork_show("modules/local/metaextract/main.nf")


def test_compute_config_code_is_identical_to_dev_test():
    assert config_code(V120) == config_code(DEV)


def test_preprocess_and_output_are_copies_of_dev_test():
    for name in ("preprocess.py", "process-output.json"):
        assert (V120 / name).read_bytes() == (DEV / name).read_bytes(), name


def test_input_mapping_adds_only_the_hmf_switch():
    assert load(V120, "process-input.json") == dict(
        load(DEV, "process-input.json"), skip_report_hmf="$.dataset.params.skip_options.skip_report_hmf")


def test_form_adds_only_the_hmf_switch():
    new, dev = load(V120, "process-form.json"), load(DEV, "process-form.json")
    switch = new["form"]["properties"]["skip_options"]["properties"].pop("skip_report_hmf")
    assert (switch["type"], switch["default"], switch["title"]) == ("boolean", False, "Skip HMF driver annotation")
    assert new["form"]["title"].endswith("(LRsomatic 1.2.0, test)")
    for form in (new, dev):
        del form["form"]["title"], form["form"]["description"]
    assert new == dev


def test_every_mapped_param_exists_in_the_pinned_schema():
    props = schema_properties()
    unknown = {k for k in load(V120, "process-input.json")
               if k not in props and k not in {"extra_params_json", "monochrome_logs"}}
    assert not unknown, sorted(unknown)
    assert props["skip_report_hmf"]["type"] == "boolean" and props["skip_report_hmf"].get("default", False) is False
