// The workflow of the two metric components `mapping_metrics_spot` and `mapping_metrics_sc`:
// both name this file as their script, and the component tells its subtask with
// `info.metric_type` in its config. collect_scores keeps the metrics of that subtask
// (`--metric_type`): BEASTsim also gives a single-cell tool spot metrics, which are not used.

include { ASSIGNMENT as ASSIGN_SPOT } from "${meta.resources_dir}/assignment/main.nf"
include { ASSIGNMENT as ASSIGN_SC } from "${meta.resources_dir}/assignment/main.nf"
include { METRICS } from "${meta.resources_dir}/metrics/main.nf"

// the settings of the spot test profile of scspatialmap (conf/test_spot.config), the others
// as the defaults in its nextflow.config: [metrics, overlap_k_values, geometry_k_values,
// density_radii, pct_least_abundant_genes]; the mode ('spot' or 'sc') goes in front
metrics_settings = ["all", "50,100,150", "10,30", "200,300", "0.01,0.1,0.2"]
// to_categorical_methods = 'max' in the test profile: every cell to its spot with the highest
// weight. in the sc subtask a position is assigned to the spot it falls in, with the layout and
// spot size in the ground truth; the module then only checks the name of the layout and puts
// it in the tool name, `<tool>-<layout>` as in scspatialmap
spot_assignment = "max"
// in the spot subtask a position is moved to its nearest spot center, also when it lies outside
// every spot, and written as a spot tool writes its prediction, with probability 1 for that
// spot: BEASTsim then scores it as a spot tool, on the assignment and on the probabilities
position_assignment = "nearest"
// the spot metrics that are left out for positions moved to their nearest spot: the cross
// entropy of the weights says nothing for weights that are all 0 or 1
position_exclude = ["cros_c_w"]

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
      def method = type == "spot"
        ? spot_assignment
        : (metric_type == "spot" ? position_assignment : state.layout)
      def meta = [id: state.dataset_id.replaceAll(/[^A-Za-z0-9_-]/, "_"), run_id: id, type: type]
      def tool = "${state.method_id.replace('_', '-')}-${method}".toString()
      // a position is assigned to a spot of the ground truth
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

  // the mode of the subtask: 'spot' for the predictions of spot tools and for the positions
  // moved to their nearest spot, 'sc' for positions. BEASTsim itself tells the kind of tool
  // from the prediction (a spot tool has layers['probs'])
  METRICS(predictions_ch, [metric_type] + metrics_settings)

  output_ch = METRICS.out.results
    | map { meta, csvs -> [meta.run_id, [metric_files: csvs instanceof List ? csvs : [csvs]]] }
    | join(input_ch)
    | map { id, metric_state, state -> [id, state + metric_state] }
    | collect_scores.run(
      // the two metric components each have this step: a key of its own for each
      key: "collect_scores_" + metric_type,
      fromState: { id, state ->
        def args = [
          input: state.metric_files,
          metric_type: metric_type,
          dataset_id: state.dataset_id,
          method_id: state.method_id
        ]
        if (metric_type == "spot" && state.prediction_type == "sc") {
          args.exclude = position_exclude
        }
        args
      },
      toState: { id, output, state -> [output: output.output] }
    )

  emit:
  output_ch
}
