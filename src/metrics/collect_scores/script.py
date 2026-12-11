import json
import re

## VIASH START
par = {
  "input": ["metrics/tiny_spot/tangram-max/tiny_spot_tangram-max_summary.json"],
  "metric_type": "spot",
  "exclude": [],
  "dataset_id": "tiny_spot",
  "method_id": "tangram",
  "output": "score.json",
}
## VIASH END


def metric_id(name, cells):
  """
  The BEASTsim metric name as an OpenProblems id: lower case letters, digits and _. A metric of
  single cells is computed on all cells and again on the cells in a spot (`cells`: `in_spot`);
  the second gets the suffix `_in_spot`.
  """
  new_id = re.sub(r"[^a-z0-9_]", "_", name.lower().replace("%", "pct"))
  if cells and cells != "all":
    new_id += "_" + re.sub(r"[^a-z0-9_]", "_", cells.lower())
  return new_id


print("Read the summary files", flush=True)
# per metric, the mean over the items of every seed, as BEASTsim reduces it in summary.json
per_seed = {}
for path in par["input"]:
  if not str(path).endswith("_summary.json"):
    continue
  with open(path) as f:
    summary = json.load(f)
  results = summary.get("results", [])
  print(f"  {path}: {len(results)} results", flush=True)
  for result in results:
    # only the metrics of the subtask: BEASTsim gives a single-cell tool its single-cell metrics
    # (mode sc) and spot metrics (mode spot, on the spot each position falls in)
    if result.get("mode", "spot") != par["metric_type"]:
      continue
    if result.get("mean") is None:
      continue
    # the share of all cells placed outside every spot: no good direction on a Visium layout,
    # where most true cells lie between spots (kept for the cells in a spot)
    if result["metric"] == "reach_c" and result.get("cells", "all") == "all":
      continue
    # run-to-run metrics compare the seeds of a run; every run of the task has one seed
    if re.search(r"(^|[-_])rr([-_]|$)", result["metric"]):
      continue
    key = metric_id(result["metric"], result.get("cells"))
    if key in (par.get("exclude") or []):
      continue
    per_seed.setdefault(key, {})
    seed = result.get("seed")
    if seed in per_seed[key]:
      raise ValueError(f"metric {result['metric']} ({key}) appears twice for seed {seed}")
    per_seed[key][seed] = float(result["mean"])

if not per_seed:
  raise ValueError(f"no metric value of type '{par['metric_type']}' found in the summary files")

print("Write the scores", flush=True)
# the mean over the seeds; one seed per run in this task
values = {key: sum(seeds.values()) / len(seeds) for key, seeds in per_seed.items()}
metric_ids = sorted(values)
output = {
  "dataset_id": par["dataset_id"],
  "method_id": par["method_id"],
  "metric_ids": metric_ids,
  "metric_values": [values[m] for m in metric_ids],
}
with open(par["output"], "w") as f:
  json.dump(output, f, indent=2)
print(f"  {len(metric_ids)} metrics written to {par['output']}", flush=True)
