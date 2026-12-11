# mapping_metrics

The shared workflow (`main.nf`) of the two metric components, one per subtask:

- `src/metrics/mapping_metrics_spot` (`info.metric_type: spot`): every cell is scored by the
  spot it is mapped to;
- `src/metrics/mapping_metrics_sc` (`info.metric_type: sc`): every cell is scored by its
  predicted position.

Both configs name `main.nf` of this directory as their script; this directory has no config of
its own, so it is not a component.

A method or control is in the subtasks named in its `info.method_types`, and `run_benchmark`
runs a metric component only on the runs of its own subtask:

- spot methods and spot controls (`[spot]`) return a cell x spot matrix and are in the spot
  subtask;
- sc controls (`[sc]`) return a position for each cell and are in the sc subtask only;
- sc methods (`[sc, spot]`) return a position for each cell and are in both. They are run once
  per subtask: for the sc subtask on all cells (`sc_all`), for the spot subtask on the cells in
  a spot (`sc`, the input of the spot methods). If the dataset has no `sc_all`, or it is the
  same file as `sc`, they are run once and that prediction is scored in both subtasks. For the
  spot subtask the ASSIGNMENT module of scspatialmap moves every position to its nearest spot
  center, also when it lies outside every spot (method `nearest`), and writes it as the
  prediction of a spot method, with a weight of 1 for that spot. BEASTsim then computes every
  spot metric on it, the ones on the weights (`_w`) included; only the cross entropy of the
  weights (`cros_c_w`) is left out for them, as it says nothing for weights of 0 or 1.

A metric belongs to one component, and `collect_scores` keeps the metrics of the subtask of its
component, so a metric of the spot subtask is scaled between the spot controls (`true_mapping`,
`random_mapping`) and a metric of the sc subtask between the sc controls (`true_positions`,
`random_uniform_positions`). The lists of metrics in the two configs are written by
`scripts/project/update_metric_list.py`.
