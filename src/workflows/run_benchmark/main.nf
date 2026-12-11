include { checkItemAllowed; paramsetsFromVariants; expandParamsets; methodMatchesParamset; checkMethodAllowed; readTaskResources; readTaskAttempts; laminUri } from "${meta.resources_dir}/helper.nf"

workflow auto {
  findStates(params, meta.config)
    | meta.workflow.run(
      auto: [publish: "state"]
    )
}

// construct list of methods and control methods
methods = [
  true_mapping,
  random_mapping,
  true_positions,
  random_uniform_positions,
  tangram,
  tangram_refined,
  tangram2,
  polyomino,
  graphst,
  stem,
  cytospace,
  stem_positions,
  simo,
  spatrio,
  celltrek,
  cmap
]

// construct list of metrics
metrics = [
  mapping_metrics_spot,
  mapping_metrics_sc
]

// turn Groovy GStrings (e.g. interpolated argument defaults in component
// configs) into plain strings, so the results YAML loads in any YAML reader
def plainStrings(obj) {
  if (obj instanceof GString) return obj.toString()
  if (obj instanceof Map) return obj.collectEntries{ k, v -> [(plainStrings(k)): plainStrings(v)] }
  if (obj instanceof Collection) return obj.collect{ plainStrings(it) }
  return obj
}

// the subtasks of the task: 'spot' (every cell is scored by the spot it is mapped to) and 'sc'
// (by its predicted position). a metric component is in the subtask of its info.metric_type
subtasks = ["spot", "sc"]

// the subtasks a method or control is in, its info.method_types
def methodTypes(comp) {
  comp.config.info.method_types ?: ["spot"]
}

// the kind of prediction a method returns: 'sc' (a position for each cell) if it is in the sc
// subtask, else 'spot' (a cell x spot matrix). this is also its own subtask; a method that
// returns positions can be in the spot subtask as well (info.method_types: [sc, spot]), where
// its positions are scored by the spot they are assigned to
def methodType(comp) {
  methodTypes(comp).contains("sc") ? "sc" : "spot"
}

// the single cells a run gets: in the sc subtask all cells of the dataset, if it has a file of
// them; in the spot subtask the cells in a spot, for every kind of method
def scInput(state) {
  state.subtask == "sc" && state.input_sc_all ? state.input_sc_all : state.input_sc
}

// the md5 checksum of a file
def md5Of(path) {
  def digest = java.security.MessageDigest.getInstance("MD5")
  path.withInputStream { stream ->
    def buffer = new byte[1 << 20]
    def n
    while ((n = stream.read(buffer)) > 0) {
      digest.update(buffer, 0, n)
    }
  }
  digest.digest().encodeHex().toString()
}

// whether the two subtasks get the same single cells: the dataset has no file of all cells, or
// it is the file of the cells in a spot (the same path, or the same size and checksum)
def scShared(state) {
  def sc = state.input_sc
  def sc_all = state.input_sc_all
  if (!sc_all || sc.toUriString() == sc_all.toUriString()) {
    return true
  }
  sc.size() == sc_all.size() && md5Of(sc) == md5Of(sc_all)
}

// the subtasks a run of a method is scored in: its own subtask, and if the two subtasks get
// the same single cells, the other subtasks of the method as well, so it is run once
def runSubtasks(state, comp) {
  state.sc_shared && state.subtask == methodType(comp)
    ? [state.subtask] + (methodTypes(comp) - state.subtask)
    : [state.subtask]
}

// the inputs of process_task_results, from the results directory of the run
def reportInputs(state) {
  def results_dir = state.output_results
  [
    input_task_info: results_dir.resolve("task_info.yaml"),
    input_dataset_info: results_dir.resolve("dataset_uns.yaml"),
    input_method_configs: results_dir.resolve("method_configs.yaml"),
    input_metric_configs: results_dir.resolve("metric_configs.yaml"),
    input_scores: results_dir.resolve("score_uns.yaml"),
    input_runs: results_dir.resolve("runs.yaml")
  ]
}

// the outputs of process_task_results as files to publish in the directory `dir`
def reportFiles(String dir, Map state) {
  def files = [
    output_combined: "task_results.json",
    output_report: "report.html",
    output_quality_control: "quality_control.json",
    output_results: "results.json",
    output_task_info: "task_info.json",
    output_dataset_info: "dataset_info.json",
    output_method_info: "method_info.json",
    output_metric_info: "metric_info.json"
  ].findAll { key, name -> state[key] }
  [dir, files.collect{ key, name -> state[key] }, files.collect{ key, name -> dir + "/" + name }]
}

// the file names of the outputs that can be stored with --store_steps
store_filenames = [
  method: "prediction.h5ad",
  metric: "score.json"
]

// which methods are run on a dataset: only in their own subtasks, only for their own
// paramsets, and only if allowed by --methods_include/--methods_exclude. there is one version of each
// dataset (raw counts), so there is no check on the normalization
method_filter = { id, state, comp ->
  def paramset_check = methodMatchesParamset(state, comp.config.name)
  def method_check = checkMethodAllowed(
    comp.config.name,
    state.paramset_name,
    state.methods_include,
    state.methods_exclude
  )

  // if the two subtasks get the same single cells, a method is run in its own subtask only
  // and that run is scored in its other subtasks too (see runSubtasks)
  def subtask_check = methodTypes(comp).contains(state.subtask) &&
    !(state.sc_shared && state.subtask != methodType(comp))

  subtask_check && paramset_check && method_check
}

// which metrics are run on a prediction: the ones of the subtask of its run, and of those the
// ones the user asked for
metric_filter = { id, state, comp ->
  comp.config.info.metric_type == state.subtask && checkItemAllowed(
    comp.config.name,
    state.metrics_include,
    state.metrics_exclude,
    "metrics_include",
    "metrics_exclude"
  )
}

// the id of a run is the chain of steps that led to it:
// <dataset_id>/<method_id>/<paramset_name>/<metric_id>
// a method that is in a second subtask has a second run there, with the subtask in its id:
// <dataset_id>/<method_id>/<paramset_name>/<subtask>/<metric_id>
// (not if the two subtasks get the same single cells: its one run is then scored in both)
method_run_id = { id, state, comp ->
  def run_id = id + "/" + comp.config.name + "/" + (state.paramset_name ?: "default")
  state.subtask == methodType(comp) ? run_id : run_id + "/" + state.subtask
}
metric_run_id = { id, state, comp ->
  id + "/" + comp.config.name
}

// the runs of a step that will be attempted: one per component that passes the
// filter. what a run is, is recorded here rather than derived from its id. the
// uids tell which version of the dataset and of the component a run used, so a
// later benchmark can tell whether it would be any different.
def attemptedRuns(ch, String step, List components, Closure filter, Closure run_id) {
  ch.flatMap{ id, state ->
    def component_uids = state.component_uids ? readYaml(state.component_uids) : [:]
    components
      .findAll{ comp -> filter(id, state, comp) }
      .collect{ comp ->
        def new_id = run_id(id, state, comp)
        def run = [
          run_id: new_id,
          // the run of which this run used the output
          parent_run_id: step == "method" ? null : id,
          step: step,
          subtask: state.subtask,
          // the subtasks a method run is scored in
          subtasks: step == "method" ? runSubtasks(state, comp) : [state.subtask],
          dataset_id: state.dataset_uns.dataset_id,
          normalization_id: state.dataset_uns.normalization_id,
          method_id: step == "method" ? comp.config.name : state.method_id,
          paramset_name: state.paramset_name,
          paramset: state.paramset,
          metric_component: step == "metric" ? comp.config.name : null,
          component_uid: component_uids[comp.config.namespace + "/" + comp.config.name],
          dataset_artifacts: [
            sc: laminUri(state.input_sc),
            sc_all: state.input_sc_all ? laminUri(state.input_sc_all) : null,
            // the single cells this run used: `sc` or `sc_all`
            sc_input: scInput(state) == state.input_sc ? "sc" : "sc_all",
            sp: laminUri(state.input_sp),
            solution: laminUri(state.input_solution)
          ]
        ]
        [new_id, [run: run]]
      }
  }
}

// the runs of a step that finished, with the resources they used, and for a
// metric, its scores. if the step is listed in --store_steps, the output of a
// run is published at its id, so next to the outputs of the steps it was
// derived from.
def finishedRuns(ch, String step) {
  ch.map{ id, state ->
    def output_file = state[step + "_output"]
    def run = [run_id: id, resources: readTaskResources(output_file)]
    if (state.score_uns) {
      run += state.score_uns.subMap(["metric_ids", "metric_values"])
    }
    if (step in (state.store_steps ?: [])) {
      run.output = id + "/" + store_filenames[step]
    }
    [id, [run: run, output_file: output_file]]
  }
}

workflow run_wf {
  take:
  input_ch

  main:

  /****************************
   * EXTRACT DATASET METADATA *
   ****************************/
  dataset_ch = input_ch
    // store join id
    | map{ id, state -> 
      [id, state + ["_meta": [join_id: id], sc_shared: scShared(state)]]
    }

    // extract the dataset metadata
    // the ready files made by scspatialmap have no OpenProblems metadata in uns:
    // the dataset id is then the id of the run
    | extract_uns_metadata.run(
      fromState: [input: "input_solution"],
      toState: { id, output, state ->
        def uns = readYaml(output.output)?.uns ?: [:]
        state + [
          dataset_uns: [dataset_id: id] + uns
        ]
      }
    )

  /***************************
   * RUN METHODS AND METRICS *
   ***************************/
  paramset_ch = dataset_ch

    // expand the channel so parameterised methods run once per paramset.
    // the paramsets are read from the --paramsets file if provided, and
    // default to the method components' info.variants.
    | flatMap { id, state ->
      def method_paramsets = state.paramsets
        ? readYaml(state.paramsets)
        : paramsetsFromVariants(methods)
      expandParamsets(id, state, method_paramsets)
    }

    // one event per subtask: a method is run once in each of its subtasks (see method_filter),
    // so a method with info.method_types [sc, spot] is run twice, on the cells of each subtask,
    // unless the two subtasks get the same cells
    | flatMap { id, state ->
      subtasks.collect { subtask -> [id, state + [subtask: subtask]] }
    }

  method_ch = paramset_ch

    // run all methods
    | runEach(
      components: methods,
      filter: method_filter,
      id: method_run_id,

      // use 'fromState' to fetch the arguments the component requires from the overall state,
      // along with the paramset arguments (if any)
      fromState: { id, state, comp ->
        def new_args = [
          input_sc: scInput(state),
          input_sp: state.input_sp
        ]
        if (comp.config.info.type == "control_method") {
          new_args.input_solution = state.input_solution
        }
        new_args + (state.paramset ?: [:])
      },

      // use 'toState' to publish that component's outputs to the overall state
      toState: { id, output, state, comp ->
        state + [
          method_id: comp.config.name,
          method_type: methodType(comp),
          method_subtasks: runSubtasks(state, comp),
          method_run_id: id,
          method_output: output.output
        ]
      }
    )

  // one event per subtask a method run is scored in
  method_subtask_ch = method_ch
    | flatMap { id, state ->
      state.method_subtasks.collect { subtask -> [id, state + [subtask: subtask]] }
    }

  metric_ch = method_subtask_ch

    // run all metrics
    | runEach(
      components: metrics,

      filter: metric_filter,
      id: metric_run_id,

      // use 'fromState' to fetch the arguments the component requires from the overall state
      fromState: { id, state, comp ->
        [
          input_solution: state.input_solution,
          input_prediction: state.method_output,
          prediction_type: state.method_type,
          // positions can only be scored on a grid or visium layout; for other layouts the
          // metric fails for sc methods, which is recorded as a failed run
          layout: state.dataset_uns.spot_geometry?.method ?: "grid",
          dataset_id: state.dataset_uns.dataset_id,
          method_id: state.method_id
        ]
      },
      // use 'toState' to publish that component's outputs to the overall state
      toState: { id, output, state, comp ->
        state + [
          metric_id: comp.config.name,
          metric_output: output.output
        ]
      }
    )

  // read the scores, tagged with the paramset used for the method (null for
  // control methods and methods without paramsets) and with the ids of the
  // runs that produced them, so their resource usage can be found in the trace
  scored_ch = metric_ch
    | map{ id, state ->
      def score_uns = readJson(state.metric_output) + [
        paramset_name: state.paramset_name,
        paramset: state.paramset,
        subtask: state.subtask,
        metric_component: state.metric_id,
        metric_run_id: id,
        run_ids: [state.method_run_id]
      ]
      [id, state + [score_uns: score_uns]]
    }

  score_ch = scored_ch
    | joinStates { ids, states ->
      ["output", [score_uns: states.collect{it.score_uns}]]
    }

  /*******************
   * RECORD THE RUNS *
   *******************/
  attempted_ch = attemptedRuns(paramset_ch, "method", methods, method_filter, method_run_id)
    | mix(attemptedRuns(method_subtask_ch, "metric", metrics, metric_filter, metric_run_id))
    | joinStates { ids, states ->
      ["output", [attempted_runs: states.collect{it.run}]]
    }

  finished_ch = finishedRuns(method_ch, "method")
    | mix(finishedRuns(scored_ch, "metric"))

  // the outputs of the steps listed in --store_steps, published below. the
  // process that does so gets its own tag, so its trace is not mistaken for
  // that of the run
  stored_files_ch = finished_ch
    | filter{ id, state -> state.run.output }
    | map{ id, state -> ["store:" + id, [state.output_file], [state.run.output]] }

  finished_runs_ch = finished_ch
    | joinStates { ids, states ->
      ["output", [finished_runs: states.collect{it.run}]]
    }

  /*******************
   * GATHER METADATA *
   *******************/
  meta_ch = dataset_ch
    | joinStates { ids, states ->
      // gather the dataset metadata, without the normalization id
      def dataset_uns = states.collect{state ->
        def uns = state.dataset_uns.clone()
        uns.remove("normalization_id")
        uns
      }

      // gather the task info and annotate it with the commit and timestamp
      def task_info = readYaml(meta.resources_dir.resolve("_viash.yaml"))
      // commitId is null when nextflow runs from a local checkout instead of a revision
      if (workflow.commitId) {
        task_info.commit = workflow.commitId
      }
      // the launch time -- workflow.complete is only known once the run is over
      task_info.timestamp = workflow.start.toInstant()
        .truncatedTo(java.time.temporal.ChronoUnit.SECONDS).toString()

      def new_state = [
        dataset_uns: dataset_uns,
        task_info: task_info,
        _meta: states[0]._meta
      ]

      ["output", new_state]
    }

  /*********************
   * WRITE THE RESULTS *
   *********************/
  output_ch = score_ch
    | mix(meta_ch, attempted_ch, finished_runs_ch)
    | joinStates{ ids, states ->
      def merged = states.inject([:]) { acc, m -> acc + m }

      // a run that was attempted but did not finish, failed
      def attempted_runs = merged.attempted_runs ?: []
      def finished_runs = (merged.finished_runs ?: []).collectEntries{ [it.run_id, it] }

      // how each attempt at a run ended, as listed in the trace file of nextflow:
      // the exit code, the work directory, and for a failed run, the resources it
      // used and the last lines of its stderr. empty if the trace is not enabled.
      def attempts = readTaskAttempts(attempted_runs.collect{ it.run_id })

      def runs = attempted_runs.collect{ run ->
        def finished = finished_runs[run.run_id]
        def run_attempts = attempts[run.run_id] ?: []
        def last_attempt = run_attempts ? run_attempts.last() : [:]
        def record = run + [status: finished ? "succeeded" : "failed"]
        if (last_attempt.exit_code != null) {
          // 0: succeeded, 99: not applicable to this dataset,
          // 130-145: killed, usually for using too much memory or time
          record.exit_code = last_attempt.exit_code
        }
        record += finished ?: last_attempt.subMap(["resources", "error"])
        if (run_attempts.size() > 1) {
          // the attempts before the last one, e.g. when a run was retried with more memory
          record.previous_attempts = run_attempts.init().collect{
            it.subMap(["exit_code", "resources", "error", "work_dir"])
          }
        }
        if (last_attempt.work_dir) {
          record.work_dir = last_attempt.work_dir
        }
        record
      }

      // store the scores, runs, dataset metadata, component configs and task info in one directory
      def results = [
        "score_uns.yaml": merged.score_uns,
        "runs.yaml": runs,
        "dataset_uns.yaml": merged.dataset_uns,
        "method_configs.yaml": methods.collect{it.config},
        "metric_configs.yaml": metrics.collect{it.config},
        "task_info.yaml": merged.task_info
      ]
      def results_dir = tempDir("results")
      results.each{ filename, data ->
        results_dir.resolve(filename).write(toYamlBlob(plainStrings(data)))
      }

      [ids[0], [output_results: results_dir, _meta: merged._meta]]
    }

  /*****************
   * REPORT ON RUN *
   *****************/
  // process the results as for the website, to review the quality control of
  // this run. a failure in these steps is ignored (see the labels configs in
  // common/nextflow_helpers), and the report is published on its own, so it
  // never holds up the results.
  //
  // one report per subtask (report_spot/, report_sc/), with only the methods, controls and
  // metrics of that subtask. there is no report on the two together: a method has no value for
  // the metrics of a subtask it is not in, and the report counts a missing value as the worst
  subtask_report_chs = subtasks.collect { subtask ->
    def method_ids = methods.findAll{ methodTypes(it).contains(subtask) }.collect{ it.config.name }
    def metric_ids = metrics
      .findAll{ it.config.info.metric_type == subtask }
      .collectMany{ it.config.info.metrics.collect{ m -> m.name } }
    output_ch
      | process_task_results.run(
        key: "process_task_results_" + subtask,
        fromState: { id, state ->
          reportInputs(state) + [methods_include: method_ids, metrics_include: metric_ids]
        },
        toState: { id, output, state -> output }
      )
      | map { id, state -> reportFiles("report_" + subtask, state) }
  }
  report_files_ch = subtask_report_chs[0].mix(*subtask_report_chs.tail())

  /***********************
   * PUBLISH OTHER FILES *
   ***********************/
  stored_files_ch
    | mix(report_files_ch)
    | publishFilesProc

  emit:
  output_ch
}
