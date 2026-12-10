"""
Rewrites the lists of metrics (info.metrics) of the two metric components,
src/metrics/mapping_metrics_spot/config.vsh.yaml and src/metrics/mapping_metrics_sc/config.vsh.yaml,
from metrics.json of BEASTsim, the file in which BEASTsim names its cell mapping metrics. Run it
when BEASTsim adds, removes or renames a metric:

  docker run --rm local/scspatialmap-metrics-beast:cell-mapping-benchmark cat \
    /opt/conda/lib/python3.11/site-packages/BEASTsim/modules/benchmarking/cell_mapping/metrics.json \
    > /tmp/metrics.json
  python scripts/project/update_metric_list.py /tmp/metrics.json [score_uns.yaml of a test run]

With the score_uns.yaml of a test run, it also checks that every metric of the run is in the list
of its component and that the true controls score better than the random ones on every metric in
the stated direction.

A metric belongs to one component, by the mode in which BEASTsim computes it:
- mapping_metrics_spot: the spot metrics (`floor_spot` in metrics.json), on the one-hot assignment
  of the cells to spots and on the weights of a spot tool (`_w`). BEASTsim computes the ones on
  the assignment for a single-cell tool as well (`floor_sc` too), on the spot each position is
  assigned to: this is how a single-cell method takes part in the spot subtask;
- mapping_metrics_sc: the single-cell metrics, on the positions (`floor_sc` only).

The ids follow metrics/collect_scores: lower case, `%` becomes `pct`, other signs `_`, and the
metrics of single cells computed on the cells in a spot get `_in_spot`. Run-to-run metrics
(`-rr`) are left out: every run of the task has one seed.
"""
import json
import re
import sys

import yaml

CONFIGS = {
  "spot": "src/metrics/mapping_metrics_spot/config.vsh.yaml",
  "sc": "src/metrics/mapping_metrics_sc/config.vsh.yaml",
}

# the controls of each kind of method: the true one and the random ones
CONTROLS = {
  "spot": ("true_mapping", ["random_mapping"]),
  "sc": ("true_positions", ["random_shuffle_positions", "random_uniform_positions"]),
}

# lowest value, highest value and whether higher is better, from the definitions of the metrics
# in BEASTsim (modules/benchmarking/cell_mapping/{spot,sc}/*.py); the first pattern that matches
# the BEASTsim name (without _w) is used
RANGES = [
  (r"^hits(-k)?_", 0, 1, True),                 # share of cells in the right spot / among the k nearest
  (r"^coverage_", 0, 1, True),                  # share of cells given a position
  (r"^reach_", 0, 1, False),                    # share of cells placed outside every spot
  (r"^nbr-c-", 0, 1, True),                     # share of the true neighbours kept
  (r"^nbr-ct-", 0, 1, True),                    # cosine similarity of cell type mixes (never negative)
  (r"^nbr-g-", -1, 1, True),                    # cosine similarity of mean scaled expression
  (r"^nbr-geo-", 0, 1, True),                   # kept geometry of the neighbourhood
  (r"^(census|profile)_", 0, 1, True),          # cell type domains and clustering, 0 to 1
  (r"^(cosi|cosi-la-.*)_", 0, 1, True),         # cosine similarity of counts (never negative)
  (r"^cosi-", 0, 1, True),
  (r"^(pear|ssim)_", -1, 1, True),
  (r"^jsd-", 0, 1, False),                      # Jensen-Shannon divergence, log base 2
  (r"^shan_", 0, 1, False),                     # normalized Shannon entropy of the weights
  (r"^(euc-|rmse|mae|cros_|dens-|moran)", 0, float("inf"), False),  # errors, distances, cross entropy
]

# metrics whose direction needs a word more
SPECIAL = {
  "shan_c": "Lower means sharper weights (more certain), which is not by itself more correct.",
}

# BEASTsim metrics left out of the task: the share of all cells placed outside every spot has no
# good direction on a Visium layout, where most true cells lie between spots; the same share for
# the cells in a spot (reach_c_in_spot) is kept
LEFT_OUT = {("reach_c", False)}

# what the reduction to one value is over, from the last letter group of the BEASTsim name
OVER = {"c": "every cell", "s": "every spot", "g": "every gene", "ct": "every cell type"}


def metric_id(name):
  return re.sub(r"[^a-z0-9_]", "_", name.lower().replace("%", "pct"))


def describe(name, info, in_spot):
  """The entry of a BEASTsim metric in info.metrics of its component."""
  weights = name.endswith("_w")
  base = name[:-2] if weights else name
  level = base.rsplit("_", 1)[1]
  match = next(((lo, hi, up) for pattern, lo, hi, up in RANGES if re.search(pattern, base)), None)
  if match is None:
    raise ValueError(f"no range known for the BEASTsim metric {name}: add it to RANGES")
  lo, hi, up = match
  sc_only = "floor_sc" in info and "floor_spot" not in info
  spot_only = "floor_spot" in info and "floor_sc" not in info
  if sc_only:
    on = ("the predicted position of every single cell, for the cells "
          + ("that lie in a spot in the ground truth" if in_spot else "of the dataset"))
  elif weights:
    on = "the cell x spot weights of a spot method (layers['probs']; spot methods only)"
  elif spot_only:
    on = "the one-hot assignment of every cell to its spot with the highest weight (spot methods only)"
  else:
    on = ("the one-hot assignment of every cell to a spot: for a spot method its spot with the "
          "highest weight, for a single-cell method the spot its predicted position is assigned to")
  label = info["label"] + (" (in spots)" if in_spot else "")
  if weights and "(W)" not in label and not label.endswith("W)"):
    label += " (W)"
  new_id = metric_id(name) + ("_in_spot" if in_spot else "")
  return {
    "name": new_id,
    "label": label,
    "summary": f"BEASTsim metric {name}{' on the cells in a spot' if in_spot else ''}, the mean over {OVER[level]}.",
    "description": (
      f"The BEASTsim metric `{name}` ({info['kind']}), computed on {on}, and reduced to the "
      f"mean over {OVER[level]} with a value (e.g. a cell that is placed, or placed in a spot). "
      + (SPECIAL.get(base) or f"{'Higher' if up else 'Lower'} is better.")
    ),
    "references": {"doi": []},
    "links": {},
    "min": lo,
    "max": hi,
    "maximize": up,
  }


def entries_of(metrics_json, metric_type):
  """The metrics of the component of `metric_type`, in the order of metrics.json."""
  entries = []
  for name, info in metrics_json.items():
    if "-rr" in name or "_rr" in name:
      continue
    sc_only = "floor_sc" in info and "floor_spot" not in info
    if sc_only != (metric_type == "sc"):
      continue
    if (name, False) not in LEFT_OUT:
      entries.append(describe(name, info, False))
    if name.endswith("_c") and sc_only:
      entries.append(describe(name, info, True))
  return entries


def check_run(scores, metric_type, entries):
  """Check the scores of a test run against the list of one component."""
  true, randoms = CONTROLS[metric_type]
  up = {e["name"]: e["maximize"] for e in entries}
  rows = [r for r in scores if r.get("metric_component", "").endswith("_" + metric_type)]
  by_method = {r["method_id"]: dict(zip(r["metric_ids"], r["metric_values"])) for r in rows}
  produced = {m for v in by_method.values() for m in v}
  missing = produced - set(up)
  if missing:
    raise ValueError(f"{metric_type} metrics of the run that are not in metrics.json: {sorted(missing)}")
  for rand in randoms:
    for m, v in by_method.get(true, {}).items():
      r = by_method.get(rand, {}).get(m)
      if r is None or v == r:
        continue
      if (v > r) != up[m]:
        print(f"  check {m}: {true} {v:.3f}, {rand} {r:.3f}, but {'higher' if up[m] else 'lower'} is better")
  print(f"{metric_type}: {len(produced)} metrics in the run, all in the list")


def main():
  metrics_json = json.load(open(sys.argv[1]))
  entries = {metric_type: entries_of(metrics_json, metric_type) for metric_type in CONFIGS}
  ids = [e["name"] for metric_type in CONFIGS for e in entries[metric_type]]
  if len(set(ids)) != len(ids):
    raise ValueError("two metrics get the same id")

  if len(sys.argv) > 2:
    scores = yaml.safe_load(open(sys.argv[2]))
    for metric_type in CONFIGS:
      check_run(scores, metric_type, entries[metric_type])

  # rewrite only the info.metrics block of each config, keep the rest as it is
  for metric_type, config in CONFIGS.items():
    text = open(config).read()
    start = text.index("  metrics:\n")
    end = text.index("\nresources:", start)
    block = yaml.safe_dump({"metrics": entries[metric_type]}, sort_keys=False, width=100, allow_unicode=True)
    block = "".join("  " + line if line.strip() else line for line in block.splitlines(True))
    block = block.replace(".inf", "+.inf").replace("++.inf", "+.inf")
    open(config, "w").write(text[:start] + block.rstrip("\n") + text[end:])
    print(f"{len(entries[metric_type])} metrics written to {config}")


if __name__ == "__main__":
  main()
