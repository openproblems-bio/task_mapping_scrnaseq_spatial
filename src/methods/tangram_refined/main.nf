include { TANGRAM as TANGRAM_REFINED } from "${meta.resources_dir}/tangram/main.nf"

workflow run_wf {
  take:
  input_ch

  main:
  // the module names its files after meta.id, so meta.id must be a plain name (the id of
  // the run contains slashes); the run id is kept to put the output back in its run
  TANGRAM_REFINED(
    input_ch.map { id, state -> [[id: "tangram_refined", run_id: id], state.input_sc, state.input_sp, state.seed] }, true
  )

  output_ch = TANGRAM_REFINED.out.h5ad
    | map { meta, h5ad -> [meta.run_id, [output: h5ad]] }

  emit:
  output_ch
}
