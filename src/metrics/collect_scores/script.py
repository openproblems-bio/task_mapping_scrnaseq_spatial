import json
import re

import pandas as pd

## VIASH START
par = {
  "input": ["metrics/tiny_spot/tangram-max/tiny_spot_tangram-max_spot_c.csv"],
  "dataset_id": "tiny_spot",
  "method_id": "tangram",
  "output": "score.json",
}
## VIASH END

# the columns a metric file of BEASTsim starts with (BEASTsim
# modules/benchmarking/cell_mapping/utils/tables.py: IDENTITY + seed, id)
IDENTITY = ["dataset", "setup", "tool", "tool_kind", "mode", "level", "seed", "id"]


def metric_id(name):
  """The BEASTsim metric name as an OpenProblems id: lower case letters, digits and _."""
  return re.sub(r"[^a-z0-9_]", "_", name.lower().replace("%", "pct"))


def reduce_metrics(table):
  """
  One value per metric, as `reduce_tables` of BEASTsim does with the statistic mean: the mean
  over the items (cells, spots, genes or cell types) for every seed, then the mean over the
  seeds. Rows without a seed (run-to-run metrics) form a group of their own. Values that are
  not numbers are left out, and a metric without any value gives no value.
  """
  long = table.melt(id_vars=IDENTITY, var_name="metric")
  long["value"] = pd.to_numeric(long["value"], errors="coerce")
  long = long.dropna(subset=["value"])
  per_seed = long.groupby(["metric", "seed"], sort=False, dropna=False)["value"].mean()
  return per_seed.groupby(level="metric", sort=False).mean()


print("Read the metric files", flush=True)
values = {}
for path in par["input"]:
  columns = list(pd.read_csv(path, nrows=0).columns)
  if columns[: len(IDENTITY)] != IDENTITY:
    print(f"  {path}: not a metric file, skipped", flush=True)
    continue
  table = pd.read_csv(path, dtype={column: str for column in IDENTITY[:6]})
  print(f"  {path}: {len(table)} rows, {len(columns) - len(IDENTITY)} metrics", flush=True)
  for name, value in reduce_metrics(table).items():
    new_id = metric_id(name)
    if new_id in values:
      raise ValueError(f"metric {name} ({new_id}) is in more than one metric file")
    values[new_id] = float(value)

if not values:
  raise ValueError("no metric value found in the input files")

print("Write the scores", flush=True)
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
