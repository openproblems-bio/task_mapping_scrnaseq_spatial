import json
import subprocess
from pathlib import Path

## VIASH START
meta = {"executable": "target/executable/metrics/collect_scores/collect_scores"}
## VIASH END

# two metric files in the format BEASTsim writes (tables.save_tables): the identity columns,
# seed, id and one column per metric with one value per item
Path("metrics").mkdir(exist_ok=True)
Path("metrics/c.csv").write_text(
  "dataset,setup,tool,tool_kind,mode,level,seed,id,hits_c,hits_c_w\n"
  "ds,all,tangram-max,spot,spot,c,42,cell1,1.0,0.5\n"
  "ds,all,tangram-max,spot,spot,c,42,cell2,0.0,0.25\n"
  "ds,all,tangram-max,spot,spot,c,42,cell3,1.0,\n"
)
Path("metrics/g.csv").write_text(
  "dataset,setup,tool,tool_kind,mode,level,seed,id,cosi-la-1.0%_g\n"
  "ds,all,tangram-max,spot,spot,g,42,gene1,0.2\n"
  "ds,all,tangram-max,spot,spot,g,42,gene2,0.4\n"
)
# a csv that is not a metric file is skipped
Path("metrics/other.csv").write_text("a,b\n1,2\n")

subprocess.run(
  [
    meta["executable"],
    "--input", "metrics/c.csv;metrics/g.csv;metrics/other.csv",
    "--dataset_id", "ds",
    "--method_id", "tangram",
    "--output", "score.json",
  ],
  check=True,
)

score = json.loads(Path("score.json").read_text())
print(score, flush=True)
assert score["dataset_id"] == "ds"
assert score["method_id"] == "tangram"
assert score["metric_ids"] == ["cosi_la_1_0pct_g", "hits_c", "hits_c_w"]
expected = [0.3, 2 / 3, 0.375]
assert all(abs(a - b) < 1e-12 for a, b in zip(score["metric_values"], expected)), score["metric_values"]
print("All checks passed", flush=True)
