#' Internal helper function to submit a query to the tracking SQLite database
#'
#' @param str Character string SQLite query
#' @param sqlite_db Path to SQLite database used for tracking
#' @param param List of parameters/arguments to be used in query
#'
#' @keywords internal
submit_tracking_query = function(str, sqlite_db, param = NULL) {
  # previously called submit_sqlite()
  checkmate::assert_string(str)

  # check if tracking table exists in sqlite_db; if not, create it
  table_exists <- sqlite_table_exists(sqlite_db, "job_tracking")

  if (isFALSE(table_exists)) {
    create_tracking_db(sqlite_db)
  }

  # open sqlite connection and execute query
  submit_sqlite_query(str = str, sqlite_db = sqlite_db, param = param)

}

#' Internal helper function to reset tracking SQLite database
#'
#' @param sqlite_db Path to SQLite database used for tracking
#'
#' @keywords internal
reset_tracking_sqlite_db = function(sqlite_db) {
  # this file has the SQL syntax to setup (and reset) the database
  # reset_sql <- "
  # SET foreign_key_checks = 0;
  # DROP TABLE IF EXISTS job_tracking;
  # SET foreign_key_checks = 1;
  # "
  reset_sql <- "DELETE FROM job_tracking" # delete all records
  submit_tracking_query(str = reset_sql, sqlite_db = sqlite_db)
}


#' Internal helper function to create the tracking SQLite database
#'
#' @param sqlite_db Path to SQLite database used for tracking
#'
#' @keywords internal
create_tracking_db = function(sqlite_db) {
  # previously called create_sqlite_db()
  job_spec_sql <- "
    CREATE TABLE job_tracking (
      id INTEGER PRIMARY KEY,
      parent_id INTEGER,
      child_level INTEGER DEFAULT 0,
      job_id VARCHAR NOT NULL UNIQUE,
      job_name VARCHAR,
      sequence_id VARCHAR,
      batch_directory VARCHAR,
      batch_file VARCHAR,
      compute_file VARCHAR,
      code_file VARCHAR,
      n_nodes INTEGER CHECK (n_nodes >= 1),
      n_cpus INTEGER CHECK (n_cpus >= 1),
      wall_time VARCHAR,
      mem_per_cpu VARCHAR,
      mem_total VARCHAR,
      scheduler VARCHAR,
      scheduler_options VARCHAR,
      job_obj BLOB,
      time_submitted INTEGER,
      time_started INTEGER,
      time_ended INTEGER,
      status VARCHAR(24),
      FOREIGN KEY (parent_id) REFERENCES job_tracking (id)
    );
    "
  # open sqlite connection
  submit_sqlite_query(str = job_spec_sql, sqlite_db = sqlite_db)
}


#' Internal helper funciton to insert a job into the tracking SQLite database
#'
#' @param sqlite_db Path to SQLite database used for tracking
#' @param job_id Character id of job to insert
#' @param tracking_args List of named tracking arguments
#'
#' @keywords internal
insert_tracked_job = function(sqlite_db, job_id, tracking_args = list()) {
  # previously called sqlite_insert_job()
  if (is.null(sqlite_db) || is.null(job_id)) return(invisible(NULL)) # skip out if not using DB or if job_id is NULL
  if (is.numeric(job_id)) job_id <- as.character(job_id)
  if (is.null(tracking_args$status)) tracking_args$status <- "QUEUED" # default value of first status

  insert_job_sql <- "INSERT INTO job_tracking
    (job_id, job_name, sequence_id, batch_directory,
    batch_file, compute_file, code_file,
    n_nodes, n_cpus, wall_time,
    mem_per_cpu, mem_total,
    scheduler, scheduler_options, job_obj,
    time_submitted, status)
    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)"

  # gather tracking parameters into a list
  param <- list(job_id, tracking_args$job_name, tracking_args$sequence_id,
                tracking_args$batch_directory, tracking_args$batch_file,
                tracking_args$compute_file, tracking_args$code_file,
                tracking_args$n_nodes, tracking_args$n_cpus, tracking_args$wall_time,
                tracking_args$mem_per_cpu, tracking_args$mem_total, tracking_args$scheduler,
                tracking_args$scheduler_options, tracking_args$job_obj,
                as.character(Sys.time()), tracking_args$status)

  for (i in 1:length(param)) {
    param[[i]] <- ifelse(is.null(param[[i]]), NA, param[[i]]) # convert NULL values to NA for dbExecute
  }

  # order the tracking arguments to match the query; status is always 'QUEUED' when first added to the database
  submit_tracking_query(str = insert_job_sql, sqlite_db = sqlite_db, param = param)
}


#' Add parent/child id relationship to tracking database
#'
#' @param sqlite_db Path to SQLite database used for tracking
#' @param job_id Job id of job for which to add a parent
#' @param parent_job_id Job id of the parent job to job_id
#' @param child_level Level of child; currently supports two levels
#'
#' @importFrom DBI dbConnect dbExecute dbDisconnect
#' @export
add_tracked_job_parent = function(sqlite_db = NULL, job_id = NULL, parent_job_id = NULL, child_level = 1) {
  # skip out if not using DB or job_id/parent_id is NULL
  if (is.null(sqlite_db) || is.null(job_id) || is.null(parent_job_id)) return(invisible(NULL))
  if (isFALSE(child_level %in% 1:2)) child_level <- NA # if level not 1 or 2, return NA
  if (is.numeric(job_id)) job_id <- as.character(job_id)
  if (is.numeric(parent_job_id)) parent_job_id <- as.character(parent_job_id)

  # retrieve sequence id from parent
  sequence_id_sql <- "SELECT sequence_id FROM job_tracking WHERE job_id = ?"
  sequence_id <- tryCatch({
    # open sqlite connection and execute query
    id <- submit_sqlite_query(str = sequence_id_sql, sqlite_db = sqlite_db,
                        param = list(parent_job_id), return_result = TRUE)
    if(!is.null(id[1,1])) { id[1,1] } else { NA }
  }, error = function(e) { print(e); NA})


  add_parent_sql <- "UPDATE job_tracking
    SET parent_id = (SELECT id FROM job_tracking WHERE job_id = ?),
      sequence_id = ?,
      child_level = ?
    WHERE job_id = ?"
  tryCatch({
    # open sqlite connection and execute query
    submit_sqlite_query(str = add_parent_sql, sqlite_db = sqlite_db,
                        param = list(parent_job_id, sequence_id, child_level, job_id))
  }, error = function(e) { print(e); return(NULL)})

}


#' Update job status in tracking SQLite database
#'
#' @param sqlite_db Character string specifying the SQLite database used for job tracking
#' @param job_id Character string specifying the job id to update as failed
#' @param status Character string specifying the job status to set. Must be one of:
#'   "QUEUED", "STARTED", "FAILED", "COMPLETED", "FAILED_BY_EXT"
#' @param cascade Whether to cascade terminal status to child jobs.
#' @param exclude Any job ids to ignore when cascading a status
#' @importFrom glue glue
#' @importFrom DBI dbConnect dbExecute dbDisconnect
#' @export
update_tracked_job_status <- function(sqlite_db = NULL, job_id = NULL, status, cascade = FALSE, exclude = NULL) {

  if (!checkmate::test_string(sqlite_db)) return(invisible(NULL))
  if (is.numeric(job_id)) job_id <- as.character(job_id)
  if (!checkmate::test_string(job_id)) return(invisible(NULL)) # quiet failure on invalid job id

  checkmate::assert_string(status)
  status <- toupper(status)
  checkmate::assert_subset(status, c("QUEUED", "STARTED", "FAILED", "COMPLETED", "FAILED_BY_EXT"))
  if (cascade & status %in% c("QUEUED", "STARTED", "COMPLETED")) {
    cascade <- FALSE
    warning("Only status FAILED or FAILED_BY_EXT can cascade in `update_tracked_job_status`")
  }

  now <- as.character(Sys.time())
  time_field <- switch(status,
                       QUEUED = "time_submitted",
                       STARTED = "time_started",
                       FAILED = "time_ended",
                       COMPLETED = "time_ended",
                       FAILED_BY_EXT = "time_ended"
  )

  tryCatch({
    submit_sqlite_query(str = glue("UPDATE job_tracking SET STATUS = ?, {time_field} = ? WHERE job_id = ?"),
                        sqlite_db = sqlite_db, param = list(status, now, job_id))
  }, error = function(e) { print(e); return(NULL)})

  # recursive function for "cascading" failures using status "FAILED_BY_EXT"
  if (cascade) {
    if (is.numeric(exclude)) exclude <- as.character(exclude)

    status_tree <- fmri.pipeline::get_tracked_job_status(
      job_id, return_children = TRUE, sqlite_db = sqlite_db, reconcile = FALSE
    )
    job_ids <- status_tree$job_id # get list of job ids

    for (child_job in setdiff(job_ids, c(job_id, exclude))) {
      child_status <- with(status_tree, status[which(job_ids == child_job)]) # check status
      if (child_status != "FAILED") fmri.pipeline::update_tracked_job_status(child_job, sqlite_db = sqlite_db, status = "FAILED_BY_EXT", cascade = TRUE)
    }
  }

  return(invisible(NULL))

}

# A scheduler kill can bypass the worker's final SQLite update. Check only
# the requested jobs, and never infer failure from a missing accounting row.
reconcile_slurm_failures <- function(con, jobs) {
  active <- jobs$status %in% c("QUEUED", "STARTED") &
    jobs$scheduler %in% c("slurm", "sbatch") & grepl("^[0-9]+$", jobs$job_id)
  if (!any(active)) return(FALSE)

  pending <- jobs[active, c("id", "job_id", "time_submitted")]
  accounting <- slurm_job_status(pending$job_id)
  if (!all(c("JobID", "Submit", "End", "State") %in% names(accounting))) return(FALSE)

  # Slurm can reuse numeric IDs. Require a unique record submitted close to
  # the time the client recorded sbatch's response.
  ids <- accounting$JobID
  unique_id <- !duplicated(ids) & !duplicated(ids, fromLast = TRUE)
  rows <- match(ids, pending$job_id)
  submitted <- as.POSIXct(accounting$Submit, format = "%Y-%m-%dT%H:%M:%S")
  recorded <- as.POSIXct(pending$time_submitted[rows], format = "%Y-%m-%d %H:%M:%S")
  ended <- as.POSIXct(accounting$End, format = "%Y-%m-%dT%H:%M:%S")
  failed <- which(unique_id & classify_slurm_state(accounting$State) == "failed" &
                    abs(as.numeric(difftime(submitted, recorded, units = "secs"))) <= 300 &
                    ended >= submitted)
  if (!length(failed)) return(FALSE)

  # A worker may have finished while sacct was running. Preserve terminal
  # statuses and leave dependent jobs to report their own outcome.
  RSQLite::sqliteSetBusyHandler(con, get_default_sqlite_busy_timeout())
  DBI::dbWithTransaction(con, {
    DBI::dbExecute(con, paste(
      "UPDATE job_tracking SET status = 'FAILED', time_ended = ?",
      "WHERE id = ? AND job_id = ? AND status IN ('QUEUED', 'STARTED')"
    ), params = list(as.character(ended[failed]), pending$id[rows[failed]], ids[failed]))
  })
  TRUE
}

#' Query job status in tracking SQLite database
#'
#' @param job_id The job id for which to retrieve the status
#' @param reconcile When \code{sacct} is available, check queued and started
#'   Slurm jobs for confirmed scheduler failures, including timeouts. Record
#'   these as \code{FAILED} with the scheduler end time in SQLite. Set to
#'   \code{FALSE} for a read-only query without contacting Slurm.
#' @param sqlite_db Character string of sqlite database
#' @param return_children Return child jobs of this job
#' @param return_parent Return parent jobs of this job
#' @param sequence_id Alternatively return all jobs with sequence ID; cannot specify both job ID and sequence ID
#'
#' @return An R data.frame version of the tracking database
#' @importFrom DBI dbConnect
#' @importFrom RSQLite SQLite
#' @export
get_tracked_job_status <- function(job_id = NULL, return_children = FALSE, return_parent = FALSE,
                                   sequence_id = NULL, sqlite_db,
                                   reconcile = nzchar(Sys.which("sacct"))) {
  checkmate::assert_flag(reconcile)
  if (!checkmate::test_file_exists(sqlite_db)) {
    warning("Cannot find SQLite database at: ", sqlite_db)
  }

  stopifnot("Must specify `job_id` or `sequence_id`, not both" =
              is.null(job_id) || is.null(sequence_id))

  if (!is.null(sequence_id)) {

    if (is.numeric(sequence_id)) sequence_id <- as.character(sequence_id)
    if (!checkmate::test_string(sequence_id)) return(invisible(NULL))

    str <- paste0("SELECT * FROM job_tracking WHERE sequence_id = ?")
    param <- list(sequence_id)

  } else {

    if (is.numeric(job_id)) job_id <- as.character(job_id)
    if (!checkmate::test_string(job_id)) return(invisible(NULL))
    checkmate::assert_logical(return_children)
    checkmate::assert_logical(return_parent)

    str <- paste0("SELECT * FROM job_tracking WHERE job_id = ?",
                  ifelse(return_children, " OR parent_id = (SELECT id FROM job_tracking WHERE job_id = ?)", ""),
                  ifelse(return_parent, " OR id = (SELECT parent_id FROM job_tracking WHERE job_id = ?)", ""))

    param <- as.list(rep(job_id, 1 + return_children + return_parent))
  }

  con <- dbConnect(RSQLite::SQLite(), sqlite_db)
  on.exit(dbDisconnect(con), add = TRUE)
  df <- dbGetQuery(con, str, param = param)
  if (reconcile && nrow(df) > 0L) {
    updated <- tryCatch(reconcile_slurm_failures(con, df), error = function(e) {
      warning("Could not reconcile Slurm jobs: ", conditionMessage(e), call. = FALSE)
      FALSE
    })
    if (updated) df <- dbGetQuery(con, str, param = param)
  }

  # rehydrate job_obj back into R6 class
  if (nrow(df) > 0L) df$job_obj <- lapply(df$job_obj, function(x) if (!is.null(x)) unserialize(x))
  return(df)
}


#' Internal helper function to update tracker_args object
#'
#' @param list_to_populate The list whose argument will be populated/updated
#' @param arg_name The named list element to update
#' @param new_value The new value to update the element with
#' @param append If TRUE, appends the new value to the current value using the paste function. Default: FALSE
#'
#' @keywords internal
populate_list_arg = function(list_to_populate, arg_name, new_value = NULL, append = FALSE) {

  checkmate::assert_list(list_to_populate)
  if (is.null(new_value)) return(list_to_populate) # if the new_value arg is NULL just return the list as is

  if(is.null(list_to_populate[[arg_name]]) || is.na(list_to_populate[[arg_name]])) {
    list_to_populate[[arg_name]] <- new_value # if the current arg is NULL, update with new value
  } else if (append) {
    # if it's not NULL but append is TRUE, appends new value to beginning of old value
    list_to_populate[[arg_name]] <- paste(list_to_populate[[arg_name]], new_value, sep = "\n")
  }
  return(list_to_populate)
}


#' Helper to trace back to highest level parent from a given reference id
#'
#' @param tracking_df a data.frame object extracted from the job tracking SQLite database
#' @param ref_id the id of the job from which to trace back
#'
#' @keywords internal
get_top_parent <- function(tracking_df, ref_id) {
  repeat {
    parent <- with(tracking_df, parent_id[id == ref_id])

    # if no parent found or all parents are NA, stop at current ref_id
    if (length(parent) == 0L || all(is.na(parent))) {
      break
    }

    # if multiple parents are found, take only the first to keep ref_id scalar
    if (length(parent) > 1L) {
      parent <- parent[1L]
    }

    ref_id <- parent
  }
  return(ref_id)
}


#' Helper to convert a tracking dataframe into a data.tree object
#'
#' @param tracking_df a data.frame object extracted from the job tracking SQLite databse
#'
#' @importFrom data.tree as.Node
#' @importFrom dplyr arrange
#' @importFrom magrittr %>%
#' @keywords internal
tracking_df_to_tree <- function(tracking_df) {

  tree_list <- list()

  seq_ids <- unique(tracking_df$sequence_id)

  for (this_seq_id in seq_ids) {

    if (is.na(this_seq_id)) {
      # define "general" sequence for jobs with no sequence id
      df <- subset(tracking_df, is.na(sequence_id))
      this_seq_id <- this_seq_str <- "general"
    } else {
      df <- subset(tracking_df, sequence_id == this_seq_id)
      this_seq_str <- paste0("seq_", this_seq_id)
    }

    # jobs that have no parent
    heads <- with(df, id[child_level == 0])

    # get highest level parent for each job (for grouping)
    df$head <- sapply(df$id, function(x) get_top_parent(df, x))

    # define path string field based on child level
    df$pathString <- sprintf("%s/chain%s/%s", this_seq_str,
                             sapply(df$head, function(x) which(heads == x)),
                             ifelse(df$child_level == 2,
                                    paste0(sapply(df$parent_id, function (x) with(df, job_name[id == x])),
                                           "/", df$job_name),
                                    df$job_name)
                            )

    # sort data.frame by time
    df <- df %>% arrange(child_level, time_started)

    # save dataframe as data.tree object, one element per sequence
    tree_list[[this_seq_id]] <- as.Node(df)
  }

  return(tree_list)

}
