include { GET_REFERENCE } from "${meta.resources_dir}/get_reference/main.nf"

workflow run_wf {
  take:
  input_ch

  main:
  // the module names its files after meta.id, so meta.id must be a plain name (the id of
  // the run contains slashes); the run id is kept to put the output back in its run.
  // the second input is [type, is_continuous, seeds], as in workflows/scspatialmap.nf of
  // scspatialmap: is_continuous = false gives a position for each cell; one seed gives one
  // output file
  reference_input = input_ch.multiMap { id, state ->
    ground_truth: [[id: "random_shuffle_positions", run_id: id], state.input_solution]
    settings: ["random-shuffle", false, state.seed.toString()]
  }
  GET_REFERENCE(reference_input.ground_truth, reference_input.settings)

  output_ch = GET_REFERENCE.out.h5ad
    | map { meta, h5ad -> [meta.run_id, [output: h5ad]] }

  emit:
  output_ch
}
