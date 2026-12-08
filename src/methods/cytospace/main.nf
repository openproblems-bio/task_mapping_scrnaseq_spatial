include { CYTOSPACE_PRE } from "${meta.resources_dir}/cytospace_pre/main.nf"
include { CYTOSPACE } from "${meta.resources_dir}/cytospace/main.nf"
include { CYTOSPACE_POST } from "${meta.resources_dir}/cytospace_post/main.nf"

workflow run_wf {
  take:
  input_ch

  main:
  // the modules name their files after meta.id, so meta.id must be a plain name (the id of
  // the run contains slashes); the run id is kept to put the output back in its run
  tools_ch = input_ch
    | map { id, state -> [[id: "cytospace", run_id: id], state.input_sc, state.input_sp, state.seed] }

  // the input files of CytoSPACE (as in the map_cell_to_spot subworkflow of scspatialmap)
  CYTOSPACE_PRE(tools_ch.map { meta, sc, sp, seed -> [meta, sc, sp] })

  cytospace_ch = CYTOSPACE_PRE.out.sc_rna
    | join(CYTOSPACE_PRE.out.cell_type)
    | join(CYTOSPACE_PRE.out.st)
    | join(CYTOSPACE_PRE.out.coordinates)
    | join(tools_ch.map { meta, sc, sp, seed -> [meta, seed] })

  CYTOSPACE(cytospace_ch)

  // the assigned locations back to a cell x spot matrix
  CYTOSPACE_POST(
    tools_ch
      | map { meta, sc, sp, seed -> [meta, sc, sp] }
      | join(CYTOSPACE.out.assigned_locations)
  )

  output_ch = CYTOSPACE_POST.out.h5ad
    | map { meta, h5ad -> [meta.run_id, [output: h5ad]] }

  emit:
  output_ch
}
