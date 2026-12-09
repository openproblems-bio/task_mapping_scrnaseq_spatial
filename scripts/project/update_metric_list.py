"""
Rewrites the list of metrics (info.metrics) in src/metrics/mapping_metrics/config.vsh.yaml from
metrics.json of BEASTsim, the file in which BEASTsim names its cell mapping metrics. Run it when
BEASTsim adds, removes or renames a metric:

  docker run --rm local/scspatialmap-metrics-beast:cell-mapping-benchmark cat \
    /opt/conda/lib/python3.11/site-packages/BEASTsim/modules/benchmarking/cell_mapping/metrics.json \
    > /tmp/metrics.json
  python scripts/project/update_metric_list.py /tmp/metrics.json [score_uns.yaml of a test run]

With the score_uns.yaml of a test run, it also checks that every metric of the run is in the list
and that the true controls score better than the random ones on every metric in the stated
direction.

The ids follow metrics/collect_scores: lower case, `%` becomes `pct`, other signs `_`, and the
metrics of single cells computed on the cells in a spot get `_in_spot`. Run-to-run metrics
(`-rr`) are left out: every run of the task has one seed.
"""
import json
import re
import sys

import yaml

CONFIG = "src/metrics/mapping_metrics/config.vsh.yaml"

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
    on = ("the predicted position of every single cell (methods of type `sc`), for the cells "
          + ("that lie in a spot in the ground truth" if in_spot else "of the dataset"))
  elif weights:
    on = "the cell x spot weights of a spot method (layers['probs'])"
  elif spot_only:
    on = "the one-hot assignment of every cell to its spot with the highest weight (spot methods only)"
  else:
    on = ("the one-hot assignment of every cell to a spot: for a spot method its spot with the "
          "highest weight, for a single-cell method the spot its predicted position falls in")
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


def main():
  metrics_json = json.load(open(sys.argv[1]))
  entries = []
  for name, info in metrics_json.items():
    if "-rr" in name or "_rr" in name:
      continue
    if (name, False) not in LEFT_OUT:
      entries.append(describe(name, info, False))
    if name.endswith("_c") and "floor_sc" in info and "floor_spot" not in info:
      entries.append(describe(name, info, True))
  ids = [e["name"] for e in entries]
  if len(set(ids)) != len(ids):
    raise ValueError("two metrics get the same id")

  if len(sys.argv) > 2:
    scores = {r["method_id"]: dict(zip(r["metric_ids"], r["metric_values"])) for r in yaml.safe_load(open(sys.argv[2]))}
    produced = {m for v in scores.values() for m in v if "_rr" not in m and m != "reach_c"}
    missing = produced - set(ids)
    if missing:
      raise ValueError(f"metrics of the run that are not in metrics.json: {sorted(missing)}")
    up = {e["name"]: e["maximize"] for e in entries}
    for true, randoms in [("true_mapping", ["random_mapping"]), ("true_positions", ["random_shuffle_positions", "random_uniform_positions"])]:
      for rand in randoms:
        for m, v in scores.get(true, {}).items():
          if m not in up:
            continue
          r = scores.get(rand, {}).get(m)
          if r is None or v == r:
            continue
          if (v > r) != up[m]:
            print(f"  check {m}: {true} {v:.3f}, {rand} {r:.3f}, but {'higher' if up[m] else 'lower'} is better")
    print(f"{len(produced)} metrics in the run, all in the list")

  # rewrite only the info.metrics block of the config, keep the rest as it is
  text = open(CONFIG).read()
  start = text.index("  metrics:\n")
  end = text.index("\nresources:", start)
  block = yaml.safe_dump({"metrics": entries}, sort_keys=False, width=100, allow_unicode=True)
  block = "".join("  " + line if line.strip() else line for line in block.splitlines(True))
  block = block.replace(".inf", "+.inf").replace("++.inf", "+.inf")
  open(CONFIG, "w").write(text[:start] + block.rstrip("\n") + text[end:])
  print(f"{len(entries)} metrics written to {CONFIG}")


if __name__ == "__main__":
  main()
