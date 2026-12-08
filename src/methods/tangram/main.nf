include { TANGRAM } from "${meta.resources_dir}/tangram/main.nf"
workflow run_wf {
  take:
  input_ch
  main:
  TANGRAM(
    input_ch.map { id, state -> [[id: "tangram", run_id: id], state.input_sc, state.input_sp, state.seed] },
    false
  )
  output_ch = TANGRAM.out.h5ad.map { m, h5ad -> [m.run_id, [output: h5ad]] }
  emit:
  output_ch
}
