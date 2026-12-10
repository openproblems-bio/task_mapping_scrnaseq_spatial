// The workflow of the two metric components `mapping_metrics_spot` and `mapping_metrics_sc`:
// both name this file as their script, and the component tells its subtask with
// `info.metric_type` in its config. BEASTsim computes for a spot tool its spot metrics, and for
// a single-cell tool its single-cell metrics and its spot metrics; the component keeps the ones
// of its own subtask (`--metric_type` of collect_scores).

include { ASSIGNMENT as ASSIGN_SPOT } from "${meta.resources_dir}/assignment/main.nf"
include { ASSIGNMENT as ASSIGN_SC } from "${meta.resources_dir}/assignment/main.nf"
include { METRICS as METRICS_SPOT } from "${meta.resources_dir}/metrics/main.nf"
include { METRICS as METRICS_SC } from "${meta.resources_dir}/metrics/main.nf"

// the settings of the spot test profile of scspatialmap (conf/test_spot.config), the others
// as the defaults in its nextflow.config: [metrics, overlap_k_values, geometry_k_values,
// density_radii, pct_least_abundant_genes]; the mode ('spot' or 'sc') goes in front
metrics_settings = ["all", "50,100,150", "10,30", "200,300", "0.01,0.1,0.2"]
// to_categorical_methods = 'max' in the test profile: every cell to its spot with the highest
// weight. a position (sc) is assigned to the spot it falls in, with the layout and spot size in
// the ground truth; the module then only checks the name of the layout and puts it in the tool
// name, `<tool>-<layout>` as in scspatialmap
spot_assignment = "max"

// the subtask of this component: 'spot' (the cells are scored by their spot) or 'sc' (by their
// position)
metric_type = meta.config.info.metric_type
component_name = meta.config.name
if (!(metric_type in ["spot", "sc"])) {
  error "info.metric_type of ${component_name} must be 'spot' or 'sc', got '${metric_type}'"
}

workflow run_wf {
  take:
  input_ch

  main:
  // the modules name their files after meta.id and the METRICS module checks the file names
  // against it, so meta.id must be a plain name: the dataset id without other signs. the run
  // id is kept to put the output back in its run. BEASTsim does not accept a tool name with
  // '_', so the tool is named after the method id with '-' (e.g. true-mapping-max); the
  // score file gets the method id itself
  assignment_ch = input_ch
    | map { id, state ->
      def type = state.prediction_type ?: "spot"
      if (metric_type == "sc" && type != "sc") {
        error "${component_name} scores positions only: ${id} is a prediction of type '${type}'"
      }
      def method = type == "sc" ? state.layout : spot_assignment
      def meta = [id: state.dataset_id.replaceAll(/[^A-Za-z0-9_-]/, "_"), run_id: id, type: type]
      def tool = "${state.method_id.replace('_', '-')}-${method}".toString()
      // a position is assigned to a spot with the layout of the ground truth
      def gt = type == "sc" ? state.input_solution : []
      [meta, state.input_prediction, tool, gt, method]
    }
    | branch { meta, pred, tool, gt, method ->
      spot: meta.type == "spot"
      sc: meta.type == "sc"
    }

  ASSIGN_SPOT(assignment_ch.spot, "spot")
  ASSIGN_SC(assignment_ch.sc, "sc")

  predictions_ch = ASSIGN_SPOT.out.predictions
    | mix(ASSIGN_SC.out.predictions)
    | map { meta, tool, predictions -> [meta.run_id, meta, tool, predictions] }
    | join(input_ch)
    | map { run_id, meta, tool, predictions, state -> [meta, tool, predictions, state.input_solution] }
    | branch { meta, tool, predictions, gt ->
      spot: meta.type == "spot"
      sc: meta.type == "sc"
    }

  // the mode goes to the module as scspatialmap passes it, but BEASTsim itself tells the kind of
  // tool from the prediction (a spot tool has layers['probs']) and computes the sc and spot metrics
  // of a position prediction alike; the split in two processes only keeps them apart in the trace
  METRICS_SPOT(predictions_ch.spot, ["spot"] + metrics_settings)
  METRICS_SC(predictions_ch.sc, ["sc"] + metrics_settings)

  output_ch = METRICS_SPOT.out.results
    | mix(METRICS_SC.out.results)
    | map { meta, csvs -> [meta.run_id, [metric_files: csvs instanceof List ? csvs : [csvs]]] }
    | join(input_ch)
    | map { id, metric_state, state -> [id, state + metric_state] }
    | collect_scores.run(
      // the two metric components each have this step: a key of its own for each
      key: "collect_scores_" + metric_type,
      fromState: { id, state ->
        [
          input: state.metric_files,
          metric_type: metric_type,
          dataset_id: state.dataset_id,
          method_id: state.method_id
        ]
      },
      toState: { id, output, state -> [output: output.output] }
    )

  emit:
  output_ch
}
