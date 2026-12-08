include { ASSIGNMENT } from "${meta.resources_dir}/assignment/main.nf"
include { METRICS } from "${meta.resources_dir}/metrics/main.nf"

// the settings of the spot test profile of scspatialmap (conf/test_spot.config), the others
// as the defaults in its nextflow.config: [mode, metrics, overlap_k_values, geometry_k_values,
// density_radii, pct_least_abundant_genes]
metrics_settings = ["spot", "all", "50,100,150", "10,30", "200,300", "0.01,0.1,0.2"]
// to_categorical_methods = 'max' in the test profile: every cell to its spot with the highest weight
assignment_method = "max"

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
      def meta = [id: state.dataset_id.replaceAll(/[^A-Za-z0-9_-]/, "_"), run_id: id]
      def tool = "${state.method_id.replace('_', '-')}-${assignment_method}".toString()
      [meta, state.input_prediction, tool, [], assignment_method]
    }

  ASSIGNMENT(assignment_ch, "spot")

  metrics_ch = ASSIGNMENT.out.predictions
    | map { meta, tool, predictions -> [meta.run_id, meta, tool, predictions] }
    | join(input_ch)
    | map { run_id, meta, tool, predictions, state -> [meta, tool, predictions, state.input_solution] }

  METRICS(metrics_ch, metrics_settings)

  output_ch = METRICS.out.results
    | map { meta, csvs -> [meta.run_id, [metric_files: csvs instanceof List ? csvs : [csvs]]] }
    | join(input_ch)
    | map { id, metric_state, state -> [id, state + metric_state] }
    | collect_scores.run(
      fromState: { id, state ->
        [input: state.metric_files, dataset_id: state.dataset_id, method_id: state.method_id]
      },
      toState: { id, output, state -> [output: output.output] }
    )

  emit:
  output_ch
}
