"""
Check the outputs of the end-to-end test run (scripts/run_benchmark/run_test_local.sh) and the
configs of the components it ran.

- every method and control method in src/ made a prediction and got a score, both published
  with --store_steps and listed as succeeded in runs.yaml;
- every prediction and score has the fields its file spec in src/api requires
  (file_prediction.yaml, file_score.yaml), and the fields its method type needs;
- every method, control method and metric config passes check_config of the openproblems
  package, as common/component_tests/check_config.py runs it on a built config (helpers
  without info.type are skipped).

Runs in the image openproblems/base_python:1 (anndata, openproblems) from the root of the
repository. Exits with 1 if any check fails.

Usage: python scripts/run_benchmark/check_test_outputs.py --results <publish dir> --data <dir>
"""

import argparse
import glob
import json
import math
import os
import sys
import traceback

import anndata as ad
import numpy as np
import yaml
from openproblems.project import check_config, read_viash_config

parser = argparse.ArgumentParser()
parser.add_argument("--results", required=True, help="the publish dir of the test run")
parser.add_argument("--data", required=True, help="the dir with sc, sc_all, sp and solution.h5ad")
args = parser.parse_args()

failures = []
n_checks = 0


def check(ok, what, error=""):
  global n_checks
  n_checks += 1
  status = "ok  " if ok else "FAIL"
  print(f"  [{status}] {what}" + ("" if ok else f": {error}"), flush=True)
  if not ok:
    failures.append(f"{what}: {error}")
  return ok


def read_spec(path):
  with open(path) as f:
    return yaml.safe_load(f)["info"]["format"]


def components(namespace):
  """The names of the components in src/<namespace>, from their configs."""
  names = []
  for path in sorted(glob.glob(f"src/{namespace}/*/config.vsh.yaml")):
    with open(path) as f:
      names.append(yaml.safe_load(f)["name"])
  return names


def built_config(namespace, name):
  return f"target/nextflow/{namespace}/{name}/.config.vsh.yaml"


def check_prediction(path, method, method_type, spec, n_cells, n_spots):
  adata = ad.read_h5ad(path)
  # the fields the spec requires
  for slot in ["obs", "obsm", "obsp", "var", "varm", "varp", "layers", "uns"]:
    container = getattr(adata, slot)
    for field in spec.get(slot, []):
      if field.get("required", True):
        check(field["name"] in container, f"{method}: prediction has {slot}['{field['name']}']",
              f"missing (fields: {list(container.keys())})")
  if spec.get("X", {}).get("required", False):
    check(adata.X is not None, f"{method}: prediction has X", "missing")

  # the fields of its method type (both are optional in the spec, one of them is needed)
  if method_type == "spot":
    if check(adata.X is not None, f"{method}: spot prediction has X (cell x spot)", "missing"):
      x = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
      check(adata.n_vars == n_spots, f"{method}: X has one column per spot",
            f"{adata.n_vars} columns, {n_spots} spots")
      check(np.isfinite(x).all() and (x >= 0).all(), f"{method}: X is finite and >= 0",
            f"{(~np.isfinite(x)).sum()} not finite, {(x < 0).sum()} negative")
  else:
    if check("spatial" in adata.obsm, f"{method}: sc prediction has obsm['spatial']",
             f"missing (obsm: {list(adata.obsm.keys())})"):
      pos = np.asarray(adata.obsm["spatial"])
      check(pos.ndim == 2 and pos.shape[1] >= 2, f"{method}: obsm['spatial'] has x and y",
            f"shape {pos.shape}")
      check(np.isfinite(pos).all(), f"{method}: obsm['spatial'] is finite",
            f"{(~np.isfinite(pos)).sum()} values not finite")
  check(adata.n_obs in n_cells, f"{method}: one row per cell",
        f"{adata.n_obs} rows, the inputs have {sorted(n_cells)} cells")


def check_score(path, method, dataset_id, spec):
  with open(path) as f:
    score = json.load(f)
  for key in spec["keys"]:
    if not key.get("required", True):
      continue
    if not check(key["name"] in score, f"{method}: score has '{key['name']}'", "missing"):
      continue
    value = score[key["name"]]
    if key.get("multiple", False):
      check(isinstance(value, list) and len(value) > 0, f"{method}: '{key['name']}' is a list",
            f"got {value!r}")
      values = value if isinstance(value, list) else [value]
    else:
      values = [value]
    kind = {"string": str, "double": (int, float)}.get(key["type"], object)
    check(all(isinstance(v, kind) for v in values), f"{method}: '{key['name']}' is {key['type']}",
          f"got {[type(v).__name__ for v in values]}")
  if "metric_ids" in score and "metric_values" in score:
    check(len(score["metric_ids"]) == len(score["metric_values"]),
          f"{method}: as many metric values as metric ids",
          f"{len(score['metric_ids'])} ids, {len(score['metric_values'])} values")
    not_finite = [m for m, v in zip(score["metric_ids"], score["metric_values"])
                  if not isinstance(v, (int, float)) or not math.isfinite(v)]
    if not_finite:
      # not a failure: a metric can be undefined on the tiny data (e.g. a single cell type)
      print(f"  [note] {method}: not finite: {not_finite}", flush=True)
  check(score.get("method_id") == method, f"{method}: score method_id", f"{score.get('method_id')}")
  check(score.get("dataset_id") == dataset_id, f"{method}: score dataset_id",
        f"{score.get('dataset_id')}, expected {dataset_id}")


# the results of the run
runs_paths = glob.glob(os.path.join(args.results, "**", "runs.yaml"), recursive=True)
if not runs_paths:
  print(f"no runs.yaml found under {args.results}", flush=True)
  sys.exit(1)
with open(runs_paths[0]) as f:
  runs = yaml.safe_load(f) or []
print(f"Read {len(runs)} runs from {runs_paths[0]}", flush=True)

n_cells = {ad.read_h5ad(os.path.join(args.data, f"{name}.h5ad"), backed="r").n_obs
           for name in ["sc", "sc_all"] if os.path.exists(os.path.join(args.data, f"{name}.h5ad"))}
n_spots = ad.read_h5ad(os.path.join(args.data, "sp.h5ad"), backed="r").n_obs
prediction_spec = read_spec("src/api/file_prediction.yaml")
score_spec = read_spec("src/api/file_score.yaml")


def stored_file(run):
  """The published output of a run (--store_steps), relative to the publish dir."""
  if not run.get("output"):
    return None
  for base in [args.results, os.path.dirname(runs_paths[0])]:
    path = os.path.join(base, run["output"])
    if os.path.exists(path):
      return path
  return None


print("Check the predictions and scores of every method and control method", flush=True)
methods = [("methods", m) for m in components("methods")] + \
  [("control_methods", m) for m in components("control_methods")]
for namespace, method in methods:
  print(f"{namespace}/{method}", flush=True)
  config = read_viash_config(built_config(namespace, method))
  method_type = "sc" if "sc" in (config["info"].get("method_types") or ["spot"]) else "spot"

  method_runs = [r for r in runs if r.get("step") == "method" and r.get("method_id") == method]
  if not check(len(method_runs) > 0, f"{method}: run attempted", "not in runs.yaml"):
    continue
  for run in method_runs:
    ok = check(run.get("status") == "succeeded", f"{run['run_id']}: prediction made",
               f"status {run.get('status')}, exit code {run.get('exit_code')}, "
               f"error: {str(run.get('error', '')).strip()[-500:]}")
    path = stored_file(run)
    if ok and check(path is not None, f"{run['run_id']}: prediction published", f"{run.get('output')}"):
      try:
        check_prediction(path, method, method_type, prediction_spec, n_cells, n_spots)
      except Exception as e:
        check(False, f"{method}: prediction readable", repr(e))

    metric_runs = [r for r in runs if r.get("step") == "metric" and r.get("parent_run_id") == run["run_id"]]
    if not check(len(metric_runs) > 0, f"{run['run_id']}: metric run attempted",
                 "not in runs.yaml (no prediction to score)"):
      continue
    for metric_run in metric_runs:
      ok = check(metric_run.get("status") == "succeeded", f"{metric_run['run_id']}: score made",
                 f"status {metric_run.get('status')}, exit code {metric_run.get('exit_code')}, "
                 f"error: {str(metric_run.get('error', '')).strip()[-500:]}")
      path = stored_file(metric_run)
      if ok and check(path is not None, f"{metric_run['run_id']}: score published",
                      f"{metric_run.get('output')}"):
        try:
          check_score(path, method, run["dataset_id"], score_spec)
        except Exception as e:
          check(False, f"{method}: score readable", repr(e))

print("Check the configs of every component (check_config)", flush=True)
for namespace, name in methods + [("metrics", m) for m in components("metrics")]:
  path = built_config(namespace, name)
  try:
    config = read_viash_config(path)
    # a helper without info.type (e.g. metrics/collect_scores, used inside mapping_metrics) is
    # no method or metric of the task, so check_config does not apply to it
    if not (config.get("info") or {}).get("type"):
      print(f"  [skip] config {namespace}/{name}: no info.type, a helper component", flush=True)
      continue
    check_config(config)
    check(True, f"config {namespace}/{name}")
  except Exception as e:
    msg = str(e) or traceback.format_exc(limit=1)
    check(False, f"config {namespace}/{name}", f"{type(e).__name__}: {msg}")

print(f"\n{n_checks - len(failures)} of {n_checks} checks passed, {len(failures)} failed", flush=True)
for failure in failures:
  print(f"  FAIL {failure}", flush=True)
sys.exit(1 if failures else 0)
