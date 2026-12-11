"""
Check the outputs of the end-to-end test run (scripts/run_benchmark/run_test_local.sh) and the
configs of the components it ran.

- every method and control method in src/ made a prediction and got a score, both published
  with --store_steps and listed as succeeded in runs.yaml;
- every field that the file spec in src/api (file_prediction.yaml, file_score.yaml) marks as
  required is present, and every field of the spec that is present has the type the spec gives
  (double, integer or string; an integer is a valid double), the type of X for `spot` methods
  only;
- a prediction has the field its method type needs (X for `spot`, obsm['spatial'] for `sc`),
  one row per cell of its input (sc_all.h5ad in the `sc` subtask if the dataset has it, else
  sc.h5ad; for a control that returns positions, one row per cell of the ground truth) and, for `spot`, one column per spot; a score has as many values as ids, and at least
  one value is finite;
- subtasks: a method has one run in each subtask of its info.method_types (an sc method with
  `[sc, spot]` has two: on sc_all.h5ad for `sc`, on sc.h5ad for `spot`), or, if the file of all
  cells is the same as sc.h5ad, one run that is scored in each of its subtasks; a prediction
  is scored once per subtask of its run, by the metric component of that subtask
  (mapping_metrics_spot or mapping_metrics_sc), and the metric ids are metrics of that
  component only, so an sc method has spot metrics only from its run on the cells in a spot
  and sc metrics only from its run on all cells; no metric id is in both components; in
  score_uns.yaml every metric has values of the runs of its own subtask only, and of at least
  two controls of that subtask, as OpenProblems scales a metric between the controls that have
  a value for it; every method of the spot subtask has a value for every spot metric that a
  spot method has a value for, except cros_c_w, which an sc method does not have;
- every method, control method and metric config passes check_config of the openproblems
  package, as common/component_tests/check_config.py runs it on a built config (helpers
  without info.type are skipped).

Runs in the image openproblems/base_python:1 (anndata, openproblems) from the root of the
repository. Exits with 1 if any check fails; known failures (EXPECTED_FAILURES) are printed as
KNOWN and not counted as failed.

Usage: python scripts/run_benchmark/check_test_outputs.py --results <publish dir> --data <dir>
"""

import argparse
import filecmp
import glob
import json
import math
import os
import sys
import traceback

import anndata as ad
import numpy as np
import pandas as pd
import yaml
from openproblems.project import check_config, read_viash_config

parser = argparse.ArgumentParser()
parser.add_argument("--results", required=True, help="the publish dir of the test run")
parser.add_argument("--data", required=True, help="the dir with sc, sc_all, sp and solution.h5ad")
parser.add_argument("--sc_all", help="the file of all cells the run got (default: sc_all.h5ad "
                    "of --data, if it is there)")
args = parser.parse_args()

# checks that are known to fail, by name, with a part of their error message
EXPECTED_FAILURES = {
  # the BEASTsim metrics have no reference yet; this goes away when the DOI of the BEASTmap
  # paper is added to the references of the metrics (scripts/project/update_metric_list.py)
  "config metrics/mapping_metrics_spot": "One of .references.doi or .references.bibtex should be defined",
  "config metrics/mapping_metrics_sc": "One of .references.doi or .references.bibtex should be defined",
}

failures = []
known_failures = []
n_checks = 0


def check(ok, what, error=""):
  global n_checks
  n_checks += 1
  if ok:
    print(f"  [ok  ] {what}", flush=True)
  elif what in EXPECTED_FAILURES and EXPECTED_FAILURES[what] in error:
    print(f"  [KNOWN] {what}: {error}", flush=True)
    known_failures.append(f"{what}: {error}")
  else:
    print(f"  [FAIL] {what}: {error}", flush=True)
    failures.append(f"{what}: {error}")
  return ok


def info(text):
  print(f"  [info] {text}", flush=True)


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


def dtype_matches(dtype, spec_type):
  """
  Whether a numpy dtype is of the type in a file spec: an integer is a valid double, a bool is
  no double or integer.
  """
  if isinstance(dtype, pd.CategoricalDtype):
    return spec_type == "string"
  dtype = np.dtype(dtype)
  if spec_type == "double":
    return np.issubdtype(dtype, np.floating) or np.issubdtype(dtype, np.integer)
  if spec_type == "integer":
    return np.issubdtype(dtype, np.integer)
  if spec_type == "string":
    return dtype.kind in "OUS"
  return True


def value_matches(value, spec_type):
  """Whether a json value is of the type in a file spec; a bool is no double or integer."""
  if spec_type == "double":
    return isinstance(value, (int, float)) and not isinstance(value, bool)
  if spec_type == "integer":
    return isinstance(value, int) and not isinstance(value, bool)
  if spec_type == "string":
    return isinstance(value, str)
  return True


def field_dtype(container, name):
  value = container[name]
  if hasattr(value, "dtype"):
    return value.dtype
  return np.asarray(value).dtype


def check_prediction(path, method, method_type, spec, n_cells, n_spots):
  adata = ad.read_h5ad(path)
  # the fields of the spec: present if required, of the type the spec gives if present
  for slot in ["obs", "obsm", "obsp", "var", "varm", "varp", "layers", "uns"]:
    container = getattr(adata, slot)
    for field in spec.get(slot, []):
      name = field["name"]
      if name not in container:
        if field.get("required", True):
          check(False, f"{method}: prediction has {slot}['{name}']",
                f"missing (fields: {list(container.keys())})")
        continue
      if field.get("type"):
        dtype = field_dtype(container, name)
        check(dtype_matches(dtype, field["type"]),
              f"{method}: {slot}['{name}'] is {field['type']}", f"dtype {dtype}")
  x_spec = spec.get("X", {})
  if adata.X is None:
    if x_spec.get("required", False):
      check(False, f"{method}: prediction has X", "missing")
  elif x_spec.get("type") and method_type == "spot":
    # X is the cell x spot weights of a spot method (file_prediction.yaml); an sc method may
    # keep other data in X
    check(dtype_matches(adata.X.dtype, x_spec["type"]), f"{method}: X is {x_spec['type']}",
          f"dtype {adata.X.dtype}")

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
      pos = np.asarray(adata.obsm["spatial"], dtype=float)
      if check(pos.ndim == 2 and pos.shape[1] >= 2, f"{method}: obsm['spatial'] has x and y",
               f"shape {pos.shape}"):
        # a cell the method does not place has NaN as its position (file_prediction.yaml); the
        # metrics count it as a miss. Infinite values are not allowed
        unplaced = np.isnan(pos[:, :2]).any(axis=1)
        check(not np.isinf(pos).any(), f"{method}: obsm['spatial'] has no infinite values",
              f"{np.isinf(pos).sum()} infinite values")
        check(not unplaced.all(), f"{method}: at least one cell is placed",
              f"all {len(unplaced)} positions are NaN")
        info(f"{method}: {unplaced.sum()} of {len(unplaced)} cells unplaced "
             f"({unplaced.mean():.1%})")
  check(adata.n_obs == n_cells, f"{method}: one row per cell of its input",
        f"{adata.n_obs} rows, the input has {n_cells} cells")


def check_score(path, method, dataset_id, spec, metric_names, other_metric_names, component):
  with open(path) as f:
    score = json.load(f)
  for key in spec["keys"]:
    if key["name"] not in score:
      if key.get("required", True):
        check(False, f"{method}: score has '{key['name']}'", "missing")
      continue
    value = score[key["name"]]
    if key.get("multiple", False):
      check(isinstance(value, list) and len(value) > 0, f"{method}: '{key['name']}' is a list",
            f"got {value!r}")
      values = value if isinstance(value, list) else [value]
    else:
      values = [value]
    # NaN is written as a double by json, so it passes as a double here
    check(all(value_matches(v, key["type"]) for v in values),
          f"{method}: '{key['name']}' is {key['type']}",
          f"got {sorted({type(v).__name__ for v in values})}")
  ids = score.get("metric_ids") or []
  values = score.get("metric_values") or []
  if ids and values:
    check(len(ids) == len(values), f"{method}: as many metric values as metric ids",
          f"{len(ids)} ids, {len(values)} values")
    unknown = sorted(set(ids) - metric_names)
    check(not unknown, f"{method}: metric ids are metrics of {component}",
          f"not in info.metrics: {unknown}")
    other = sorted(set(ids) & other_metric_names)
    check(not other, f"{method}: no metric ids of the other subtask", f"{other}")
    finite = [isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v)
              for v in values]
    check(any(finite), f"{method}: at least one metric value is finite",
          f"all {len(values)} values are not finite")
    not_finite = [m for m, ok in zip(ids, finite) if not ok]
    if not_finite:
      # a single metric can be undefined on the tiny data (e.g. a single cell type)
      info(f"{method}: not finite: {not_finite}")
  check(score.get("method_id") == method, f"{method}: score method_id", f"{score.get('method_id')}")
  check(score.get("dataset_id") == dataset_id, f"{method}: score dataset_id",
        f"{score.get('dataset_id')}, expected {dataset_id}")


# the results of the run
runs_paths = glob.glob(os.path.join(args.results, "**", "runs.yaml"), recursive=True)
if len(runs_paths) != 1:
  print(f"expected one runs.yaml under {args.results}, found {len(runs_paths)}: {runs_paths}; "
        "use the publish dir of a single run", flush=True)
  sys.exit(1)
with open(runs_paths[0]) as f:
  runs = yaml.safe_load(f) or []
print(f"Read {len(runs)} runs from {runs_paths[0]}", flush=True)


def n_obs(path):
  return ad.read_h5ad(path, backed="r").n_obs


# the cells a run gets, as in run_benchmark: in the sc subtask the file of all cells if the
# dataset has it, in the spot subtask sc.h5ad. if the two are the same file, the two subtasks
# share the runs
sc_path = os.path.join(args.data, "sc.h5ad")
sc_all_path = args.sc_all or os.path.join(args.data, "sc_all.h5ad")
if not os.path.exists(sc_all_path):
  sc_all_path = None
sc_shared = sc_all_path is None or filecmp.cmp(sc_path, sc_all_path, shallow=False)
info(f"file of all cells: {sc_all_path}; the subtasks get {'the same' if sc_shared else 'different'} cells")
n_sc = n_obs(sc_path)
n_cells_of_input = {"sc": n_sc, "sc_all": n_obs(sc_all_path) if sc_all_path else None}
sc_input_of_subtask = {"spot": "sc", "sc": "sc_all" if sc_all_path else "sc"}
n_spots = n_obs(os.path.join(args.data, "sp.h5ad"))
n_solution = n_obs(os.path.join(args.data, "solution.h5ad"))
prediction_spec = read_spec("src/api/file_prediction.yaml")
score_spec = read_spec("src/api/file_score.yaml")
# the subtasks: a method of type `spot` or `sc` is scored by the metric component of that type
SUBTASKS = ["spot", "sc"]
metric_component = {t: f"mapping_metrics_{t}" for t in SUBTASKS}
metric_names = {}
for subtask, component in metric_component.items():
  metric_config = read_viash_config(built_config("metrics", component))
  check(metric_config["info"].get("metric_type") == subtask,
        f"{component}: info.metric_type is {subtask}", f"{metric_config['info'].get('metric_type')}")
  metric_names[subtask] = {m["name"] for m in metric_config["info"]["metrics"]}
shared = sorted(metric_names["spot"] & metric_names["sc"])
check(not shared, "no metric id is in both metric components", f"{shared}")
method_types = {}
control_methods = set()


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
  method_subtasks = sorted(config["info"].get("method_types") or ["spot"])
  method_types[method] = method_subtasks
  if namespace == "control_methods":
    control_methods.add(method)

  method_runs = [r for r in runs if r.get("step") == "method" and r.get("method_id") == method]
  if not check(len(method_runs) > 0, f"{method}: run attempted", "not in runs.yaml"):
    continue
  # one run in each subtask of the method, or one run for all of them if they share the cells
  run_subtasks = sorted(str(s) for r in method_runs for s in (r.get("subtasks") or []))
  check(run_subtasks == method_subtasks, f"{method}: one run per subtask {method_subtasks}",
        f"runs in {run_subtasks}")
  n_expected = 1 if sc_shared else len(method_subtasks)
  check(len(method_runs) == n_expected, f"{method}: {n_expected} run(s)", f"{len(method_runs)}")
  for run in method_runs:
    subtask = run.get("subtask")
    if subtask not in SUBTASKS:
      continue
    # the run of a subtask got the cells of that subtask
    sc_input = (run.get("dataset_artifacts") or {}).get("sc_input")
    check(sc_input == sc_input_of_subtask[subtask],
          f"{run['run_id']}: {subtask} run on {sc_input_of_subtask[subtask]}", f"{sc_input}")
    ok = check(run.get("status") == "succeeded", f"{run['run_id']}: prediction made",
               f"status {run.get('status')}, exit code {run.get('exit_code')}, "
               f"error: {str(run.get('error', '')).strip()[-500:]}")
    path = stored_file(run)
    if ok and check(path is not None, f"{run['run_id']}: prediction published", f"{run.get('output')}"):
      try:
        # a control that returns positions has one for every cell of the ground truth,
        # whatever single cells the run got
        n_cells = n_solution if namespace == "control_methods" and method_type == "sc" \
          else n_cells_of_input[sc_input_of_subtask[subtask]]
        check_prediction(path, method, method_type, prediction_spec, n_cells, n_spots)
      except Exception as e:
        check(False, f"{method}: prediction readable", repr(e))

    metric_runs = [r for r in runs if r.get("step") == "metric" and r.get("parent_run_id") == run["run_id"]]
    if not check(len(metric_runs) > 0, f"{run['run_id']}: metric run attempted",
                 "not in runs.yaml (no prediction to score)"):
      continue
    # one metric run per subtask of the run, of the metric component of that subtask
    components_run = sorted(str(r.get("metric_component")) for r in metric_runs)
    components_expected = sorted(metric_component[s] for s in run.get("subtasks") or [])
    check(components_run == components_expected,
          f"{run['run_id']}: scored by {components_expected} only", f"{components_run}")
    for metric_run in metric_runs:
      subtask = metric_run.get("subtask")
      if subtask not in SUBTASKS:
        continue
      other_subtask = "spot" if subtask == "sc" else "sc"
      ok = check(metric_run.get("status") == "succeeded", f"{metric_run['run_id']}: score made",
                 f"status {metric_run.get('status')}, exit code {metric_run.get('exit_code')}, "
                 f"error: {str(metric_run.get('error', '')).strip()[-500:]}")
      path = stored_file(metric_run)
      if ok and check(path is not None, f"{metric_run['run_id']}: score published",
                      f"{metric_run.get('output')}"):
        try:
          check_score(path, method, run["dataset_id"], score_spec, metric_names[subtask],
                      metric_names[other_subtask], metric_component[subtask])
        except Exception as e:
          check(False, f"{method}: score readable", repr(e))

print("Check the scores per subtask (score_uns.yaml)", flush=True)
# OpenProblems scales every metric between the controls that have a value for it, so a metric
# needs values of at least two controls, and only of methods of its own type
with open(os.path.join(os.path.dirname(runs_paths[0]), "score_uns.yaml")) as f:
  score_rows = yaml.safe_load(f) or []
# the method run behind every score row, by the id of the run
method_run = {r["run_id"]: r for r in runs if r.get("step") == "method"}
# per metric, the (method, subtask of its run) pairs with a finite value
with_value = {}
for row in score_rows:
  run = method_run.get((row.get("run_ids") or [None])[0]) or {}
  check(row.get("subtask") in (run.get("subtasks") or []) and run.get("method_id") == row["method_id"],
        f"{row.get('metric_run_id')}: the score is of the {row.get('subtask')} run of "
        f"{row['method_id']}", f"run {run.get('run_id')} in subtasks {run.get('subtasks')}")
  for metric, value in zip(row["metric_ids"], row["metric_values"]):
    if isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value):
      with_value.setdefault(metric, set()).add((row["method_id"], row.get("subtask")))
for subtask in SUBTASKS:
  component = metric_component[subtask]
  in_subtask = {m for m, types in method_types.items() if subtask in types}
  controls = control_methods & in_subtask
  check(len(controls) >= 2, f"{subtask}: at least two control methods", f"{sorted(controls)}")
  scored = {m: with_value[m] for m in sorted(metric_names[subtask]) if m in with_value}
  wrong = {m: sorted(x for x in pairs if x[1] != subtask or x[0] not in in_subtask)
           for m, pairs in scored.items()}
  wrong = {m: x for m, x in wrong.items() if x}
  check(not wrong, f"{component}: values of {subtask} runs of {subtask} methods only", f"{wrong}")
  few_controls = {m: sorted({x[0] for x in pairs} & controls) for m, pairs in scored.items()
                  if len({x[0] for x in pairs} & controls) < 2}
  check(not few_controls, f"{component}: every metric with a value has values of >= 2 "
        f"{subtask} controls", f"{few_controls}")
  check(len(scored) > 0, f"{component}: at least one metric has a value", "none")
  no_value = sorted(metric_names[subtask] - set(scored))
  info(f"{component}: {len(scored)} of {len(metric_names[subtask])} metrics have a value"
       + (f"; without a value for any method on this data: {no_value}" if no_value else ""))
# a method that returns positions is scored in the spot subtask as a spot method with one-hot
# weights, so it has every spot metric a spot method has, except the ones left out for
# positions (position_exclude in src/metrics/mapping_metrics/main.nf)
POSITION_EXCLUDE = {"cros_c_w"}
spot_only_methods = {m for m, types in method_types.items() if types == ["spot"]}
position_methods = {m for m, types in method_types.items() if "spot" in types and "sc" in types}
for method in sorted(position_methods):
  missing = sorted(
    m for m in metric_names["spot"] - POSITION_EXCLUDE
    if {x[0] for x in with_value.get(m, set())} & spot_only_methods
    and (method, "spot") not in with_value.get(m, set()))
  check(not missing, f"{method}: has every spot metric that a spot method has", f"{missing}")
  left_in = sorted(m for m in POSITION_EXCLUDE if (method, "spot") in with_value.get(m, set()))
  check(not left_in, f"{method}: has no {sorted(POSITION_EXCLUDE)} in the spot subtask", f"{left_in}")
unknown = sorted(set(with_value) - metric_names["spot"] - metric_names["sc"])
check(not unknown, "score_uns.yaml: every metric id is a metric of a metric component", f"{unknown}")

# the reports per subtask are made as a review aid and never hold up the results
for name in [f"report_{t}" for t in SUBTASKS]:
  found = glob.glob(os.path.join(args.results, "**", name, "report.html"), recursive=True)
  info(f"{name}/report.html: {'published' if found else 'not published'}")

print("Check the configs of every component (check_config)", flush=True)
for namespace, name in methods + [("metrics", m) for m in components("metrics")]:
  path = built_config(namespace, name)
  try:
    config = read_viash_config(path)
    # a helper without info.type (e.g. metrics/collect_scores, used inside the metrics) is
    # no method or metric of the task, so check_config does not apply to it
    if not (config.get("info") or {}).get("type"):
      print(f"  [skip] config {namespace}/{name}: no info.type, a helper component", flush=True)
      continue
    check_config(config)
    check(True, f"config {namespace}/{name}")
  except Exception as e:
    msg = str(e) or traceback.format_exc(limit=1)
    check(False, f"config {namespace}/{name}", f"{type(e).__name__}: {msg}")

n_failed = len(failures) + len(known_failures)
print(f"\n{n_checks - n_failed} of {n_checks} checks passed, {len(failures)} failed, "
      f"{len(known_failures)} known failures", flush=True)
for failure in known_failures:
  print(f"  KNOWN {failure}", flush=True)
for failure in failures:
  print(f"  FAIL {failure}", flush=True)
sys.exit(1 if failures else 0)
