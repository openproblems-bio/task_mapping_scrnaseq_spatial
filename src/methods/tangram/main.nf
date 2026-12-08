include { TANGRAM } from "${meta.resources_dir}/tangram/main.nf"

workflow run_wf {
  take:
  input_ch

  main:
  // the module names its files after meta.id, so meta.id must be a plain name (the id of
  // the run contains slashes); the run id is kept to put the output back in its run
  TANGRAM(
    input_ch.map { id, state -> [[id: "tangram", run_id: id], state.input_sc, state.input_sp, state.seed] },
    false
  )

  output_ch = TANGRAM.out.h5ad
    | map { meta, h5ad -> [meta.run_id, [output: h5ad]] }

  emit:
  output_ch
}
