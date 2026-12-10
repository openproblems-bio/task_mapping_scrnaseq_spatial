include { CREATE_PSEUDOSPOTS as PSEUDOSPOTS_SPOT } from "${meta.resources_dir}/create_pseudospots/main.nf"
include { CREATE_PSEUDOSPOTS as PSEUDOSPOTS_SC } from "${meta.resources_dir}/create_pseudospots/main.nf"

workflow auto {
  findStates(params, meta.config)
    | meta.workflow.run(
      auto: [publish: "state"]
    )
}

// the inputs of CREATE_PSEUDOSPOTS for the cells of a dataset, as `--mode pseudo` of scspatialmap
// gives them (workflows/scspatialmap.nf there): the module names its files after meta.id, so
// meta.id must be a plain name (the id of a dataset contains slashes); the id of the dataset is
// kept to put the output back in its state. The second input is [method, x_chunk_size,
// y_chunk_size, min_barcodes, max_barcodes, spacing, spot_diameter, aggregation,
// seq_depth_ratio, random_pseudospots, tool, setups]; the chunk sizes are those of scspatialmap
// and are not used by the visium and grid layouts.
def pseudospotsData(id, state) {
  [[id: "dataset", run_id: id], [], state.cells, []]
}
def pseudospotsArgs(state, tool) {
  [state.layout, 2, 2, state.min_barcodes, state.max_barcodes, state.spacing, state.spot_diameter, "rarify", 1.0, false, tool, "all"]
}

workflow run_wf {
  take:
  input_ch

  main:
  cells_ch = input_ch

    // the cells of the common dataset, with positions in micrometers and the dataset metadata
    | process_dataset.run(
      fromState: [input: "input", label_column: "label_column"],
      toState: [cells: "output"]
    )

  // the single cells in spots, the spots and the ground truth
  spot_input = cells_ch.multiMap { id, state ->
    data: pseudospotsData(id, state)
    args: pseudospotsArgs(state, "spot")
  }
  PSEUDOSPOTS_SPOT(spot_input.data, spot_input.args)
  spot_ch = PSEUDOSPOTS_SPOT.out.gt
    | join(PSEUDOSPOTS_SPOT.out.sc)
    | join(PSEUDOSPOTS_SPOT.out.sp)
    | map { meta, gt, sc, sp ->
      [meta.run_id, [pseudo_solution: gt, pseudo_sc: [sc].flatten()[0], pseudo_sp: [sp].flatten()[0]]]
    }

  // all cells, also those between spots, for the single-cell methods
  sc_input = cells_ch.multiMap { id, state ->
    data: pseudospotsData(id, state)
    args: pseudospotsArgs(state, "sc")
  }
  PSEUDOSPOTS_SC(sc_input.data, sc_input.args)
  sc_all_ch = PSEUDOSPOTS_SC.out.sc
    | map { meta, sc -> [meta.run_id, [pseudo_sc_all: [sc].flatten()[0]]] }

  output_ch = cells_ch
    | join(spot_ch)
    | join(sc_all_ch)
    | map { id, state, spot, sc_all -> [id, state + spot + sc_all] }

    // the dataset metadata in every file
    | add_dataset_metadata.run(
      fromState: [
        input_cells: "cells",
        input_sc: "pseudo_sc",
        input_sc_all: "pseudo_sc_all",
        input_sp: "pseudo_sp",
        input_solution: "pseudo_solution"
      ],
      toState: [
        output_sc: "output_sc",
        output_sc_all: "output_sc_all",
        output_sp: "output_sp",
        output_solution: "output_solution"
      ]
    )

    | setState(["output_sc", "output_sc_all", "output_sp", "output_solution"])

  emit:
  output_ch
}
