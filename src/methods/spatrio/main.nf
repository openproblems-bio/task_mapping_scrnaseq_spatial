include { SPATRIO } from "${meta.resources_dir}/spatrio/main.nf"

workflow run_wf {
  take:
  input_ch

  main:
  // the module names its files after meta.id, so meta.id must be a plain name (the id of
  // the run contains slashes); the run id is kept to put the output back in its run
  SPATRIO(
    input_ch.map { id, state -> [[id: "spatrio", run_id: id], state.input_sc, state.input_sp, state.seed] }
  )

  // the positions h5ad: a position for every cell in obsm['spatial']
  output_ch = SPATRIO.out.adata
    | map { meta, h5ad -> [meta.run_id, [output: h5ad]] }

  emit:
  output_ch
}
