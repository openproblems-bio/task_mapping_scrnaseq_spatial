import json
import subprocess
from pathlib import Path

## VIASH START
meta = {"executable": "target/executable/metrics/collect_scores/collect_scores"}
## VIASH END


def result(metric, mean, cells="all", seed=42):
  """One entry of `results` in the summary.json that BEASTsim writes."""
  return {
    "metric": metric,
    "mode": "spot",
    "cells": cells,
    "seed": seed,
    "n_total": 3,
    "n_with_value": 3,
    "mean": mean,
    "median": mean,
  }


def summary(results):
  """A summary.json in the format BEASTsim writes: the run, its parameters and the results."""
  return {
    "dataset": "ds",
    "setup": "all",
    "tool": "tangram-max",
    "tool_kind": "spot",
    "parameters": {"SC": {}, "Spot": {}},
    "results": results,
  }


# the summary file of a run, as BEASTsim writes one per tool, with the results of two seeds: the
# score of a metric is the mean over the seeds
Path("metrics").mkdir(exist_ok=True)
Path("metrics/ds_tangram-max_summary.json").write_text(json.dumps(summary([
  result("hits_c", 1.0),
  result("hits_c", 0.5, seed=43),
  result("hits_c", 0.5, cells="in_spot"),
  result("cosi-la-1.0%_g", 0.2),
  result("cosi-la-1.0%_g", 0.4, seed=43),
  # skipped: the share of all cells outside every spot, a run-to-run metric, no value
  result("reach_c", 0.9),
  result("shan-rr_c", 0.0, seed=None),
  result("pear_g", None),
  # kept: the share of the cells in a spot that are placed outside every spot
  result("reach_c", 0.1, cells="in_spot"),
])))
# a file that is not a summary file is skipped
Path("metrics/ds_tangram-max_c.csv").write_text("a,b\n1,2\n")


def run(inputs, output="score.json"):
  return subprocess.run(
    [
      meta["executable"],
      "--input", ";".join(inputs),
      "--dataset_id", "ds",
      "--method_id", "tangram",
      "--output", output,
    ],
    capture_output=True,
    text=True,
  )


proc = run(["metrics/ds_tangram-max_summary.json", "metrics/ds_tangram-max_c.csv"])
print(proc.stdout, proc.stderr, flush=True)
assert proc.returncode == 0, proc.returncode

score = json.loads(Path("score.json").read_text())
print(score, flush=True)
assert score["dataset_id"] == "ds"
assert score["method_id"] == "tangram"
assert score["metric_ids"] == ["cosi_la_1_0pct_g", "hits_c", "hits_c_in_spot", "reach_c_in_spot"], \
  score["metric_ids"]
expected = [0.3, 0.75, 0.5, 0.1]
assert all(abs(a - b) < 1e-12 for a, b in zip(score["metric_values"], expected)), score["metric_values"]

# a metric that appears twice for the same seed is an error
Path("metrics/dup_summary.json").write_text(json.dumps(summary([
  result("hits_c", 1.0),
  result("hits_c", 0.5),
])))
proc = run(["metrics/dup_summary.json"], output="dup.json")
assert proc.returncode != 0, "a duplicated seed must fail"
assert "appears twice for seed 42" in proc.stderr, proc.stderr
assert not Path("dup.json").exists()

# a summary without a metric value is an error (only skipped results, or no summary file)
Path("metrics/empty_summary.json").write_text(json.dumps(summary([
  result("pear_g", None),
  result("shan-rr_c", 0.0, seed=None),
])))
for inputs in [["metrics/empty_summary.json"], ["metrics/ds_tangram-max_c.csv"]]:
  proc = run(inputs, output="empty.json")
  assert proc.returncode != 0, f"no metric value must fail ({inputs})"
  assert "no metric value found" in proc.stderr, proc.stderr
  assert not Path("empty.json").exists()

print("All checks passed", flush=True)
