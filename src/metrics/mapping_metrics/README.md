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
  per subtask: for the sc subtask on all cells (`sc_all`, if the dataset has it), for the spot
  subtask on the cells in a spot (`sc`, the input of the spot methods). For the spot subtask the
  ASSIGNMENT module of scspatialmap assigns every position to its closest spot (if it lies in
  it), and BEASTsim computes its spot metrics on that assignment.

A metric belongs to one component. BEASTsim computes for a single-cell tool both its single-cell
metrics and its spot metrics; `mapping_metrics_sc` keeps only the first and
`mapping_metrics_spot` only the second, so a metric of the spot subtask is scaled between the
spot controls and a metric of the sc subtask between the sc controls. The lists of metrics in
the two configs are written by `scripts/project/update_metric_list.py`.
