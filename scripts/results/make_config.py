"""
Writes scripts/results/config.json, the release config that the OpenProblems website reads next
to the results of a task (openproblems-bio/results, `<task>/<version>/config.json`), in the format
of results/batch_integration/v2.1.0-rc3/config.json. Its presets are the subtasks of the task:

- `spot`: the methods and controls with `spot` in their `info.method_types` and the metrics of
  mapping_metrics_spot. The sc methods are in it too (`[sc, spot]`), the sc controls are not;
- `sc`: the methods and controls with `sc` in their `info.method_types` and the metrics of
  mapping_metrics_sc;

There is no preset of the two together: a method has no value for the metrics of a subtask it
is not in.

Run it from the root of the repository when a method, control, metric or dataset is added:

  python scripts/results/make_config.py [dataset id ...]

The dataset ids default to the ones in the config that is already there. Copy config.json next
to the results of a release in openproblems-bio/results.
"""
import glob
import json
import os
import sys

import yaml

OUTPUT = "scripts/results/config.json"
SUBTASKS = ["spot", "sc"]


def configs(namespace):
  """The configs of the components in src/<namespace>, by name."""
  out = []
  for path in sorted(glob.glob(f"src/{namespace}/*/config.vsh.yaml")):
    with open(path) as f:
      out.append(yaml.safe_load(f))
  return out


def method_types(config):
  """The subtasks of a method, as methodTypes() in run_benchmark."""
  return config["info"].get("method_types") or ["spot"]


def main():
  datasets = sys.argv[1:]
  if not datasets and os.path.exists(OUTPUT):
    with open(OUTPUT) as f:
      datasets = json.load(f)["presets"][0]["datasets"]

  # controls first, then methods, each in the order of their directories
  methods = {t: [] for t in SUBTASKS}
  for config in configs("control_methods") + configs("methods"):
    for t in method_types(config):
      methods[t].append(config["name"])
  metrics = {t: [] for t in SUBTASKS}
  for config in configs("metrics"):
    metric_type = (config.get("info") or {}).get("metric_type")
    if metric_type:
      metrics[metric_type] += [m["name"] for m in config["info"]["metrics"]]

  texts = {
    "spot": ("Spot", "Every cell is scored by the spot it is mapped to, with the spot metrics of "
             "BEASTsim. Spot methods return a weight for each spot: they are scored on the spot "
             "with the highest weight of each cell and on the weights themselves (W). Single-cell "
             "methods return a position: it is moved to its nearest spot center and scored as "
             "a weight of 1 for that spot. Every method is run on the cells in a spot."),
    "sc": ("Single cell", "Methods that return a position for each cell, scored by that "
           "position with the single-cell metrics of BEASTsim. The methods are run on all cells "
           "of the dataset; the metrics are given for all cells and for the cells in a spot."),
  }
  presets = [
    {
      "name": t,
      "label": texts[t][0],
      "description": texts[t][1],
      **({"default": True} if t == "spot" else {}),
      "methods": methods[t],
      "metrics": metrics[t],
      "datasets": datasets,
    }
    for t in SUBTASKS
  ]
  with open(OUTPUT, "w") as f:
    json.dump({"presets": presets}, f, indent=2)
    f.write("\n")
  for p in presets:
    print(f"{p['name']}: {len(p['methods'])} methods, {len(p['metrics'])} metrics, "
          f"{len(p['datasets'])} datasets")


if __name__ == "__main__":
  main()
