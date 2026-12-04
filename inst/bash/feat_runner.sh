# Shared by immediate execution and scheduler jobs. Each model owns a sibling lock.
feat_runner() {
  fsf="$1"; odir="$2"; token="$3"; action="$4"; njobs="${5:-}"
  lock="${fsf}.lock"
  if [ ! -f "$lock/owner" ] || [ "$(cat "$lock/owner")" != "$token" ]; then
    echo "FEAT reservation is missing or belongs to another job: $fsf" >&2
    exit 1
  fi
  started=0; interrupted=0; feat_pid=
  start_time=$(date "+%Y-%m-%d %H:%M:%S")
  finish_feat() {
    exit_code=$1
    trap - EXIT
    if [ "$started" = 1 ]; then
      mkdir -p "$odir" || exit_code=1
      if [ "$exit_code" -eq 0 ]; then
        status_file="$odir/.feat_complete"
        artifact_status=COMPLETED
      else
        status_file="$odir/.feat_fail"
        artifact_status=FAILED
        rm -f "$odir/.feat_complete" "$odir/.feat_validated.rds"
      fi
      if ! printf '%s\n%s\n' "$start_time" "$(date "+%Y-%m-%d %H:%M:%S")" > "${status_file}.tmp" ||
          ! mv "${status_file}.tmp" "$status_file"; then
        rm -f "$odir/.feat_complete"
        exit_code=1
        artifact_status=FAILED
      fi
      write_job_manifest "$odir" "fsl_l${feat_level}_feat" "$artifact_status" "$fsf"
    fi
    # Interrupted FSL descendants may still be active: retain the lock conservatively.
    if [ "$interrupted" = 0 ] && [ "$(cat "$lock/owner" 2>/dev/null)" = "$token" ]; then
      rm -f "$lock/owner" "$lock/fsl_sub.yml"
      rmdir "$lock"
    fi
    exit "$exit_code"
  }
  interrupt_feat() {
    interrupted=1
    if [ -n "$feat_pid" ]; then kill -TERM "$feat_pid" 2>/dev/null; wait "$feat_pid"; fi
    exit 143
  }
  trap 'finish_feat $?' EXIT
  trap interrupt_feat TERM INT HUP
  # A scheduler owns this outer job. FEAT must finish its fsl_sub children
  # before validation or lock release. Preserve other effective site settings.
  local fsl_sub="${FSLDIR:+$FSLDIR/bin/}fsl_sub" config
  config=$("$fsl_sub" --show_config) || { echo "Cannot verify the fsl_sub method before FEAT" >&2; exit 1; }
  if ! grep -qx 'method: shell' <<< "$config"; then
    export FSLSUB_CONF="$lock/fsl_sub.yml"
    sed 's/^method: .*/method: shell/' <<< "$config" > "$FSLSUB_CONF" || exit 1
    config=$("$fsl_sub" --show_config) || exit 1
    if ! grep -qx 'method: shell' <<< "$config"; then
      echo "FEAT requires synchronous fsl_sub execution. Configure fsl_sub with method: shell." >&2
      exit 1
    fi
  fi
  Rscript -e 'source(system.file("bin/feat_integrity.R", package="fmri.pipeline", mustWork=TRUE))' prepare "$fsf" "$action" || exit $?
  started=1
  if [ "${feat_use_retry:-0}" = 1 ]; then
    "$feat_retry_binary" "$feat_binary" "$fsf" "$njobs" &
  elif [ -n "$njobs" ]; then
    "$feat_binary" "$fsf" -P "$njobs" &
  else
    "$feat_binary" "$fsf" &
  fi
  feat_pid=$!
  wait "$feat_pid"
  exit_code=$?
  feat_pid=
  if [ "${feat_log_fallbacks:-0}" = 1 ]; then
    Rscript -e 'source(system.file("bin/log_flame_runner_fallbacks.R", package="fmri.pipeline", mustWork=TRUE))' --feat_dir "$odir" --level "$feat_level" \
      --log_txt "${feat_log_txt:-NULL}" --log_json "${feat_log_json:-NULL}" \
      --threshold "${feat_log_threshold:-warn}" || true
  fi
  [ "$exit_code" -eq 0 ] || exit "$exit_code"
  if [ "$feat_level" = 1 ]; then bash "$feat_reg_script" "$odir" || exit $?; fi
  Rscript -e 'source(system.file("bin/feat_integrity.R", package="fmri.pipeline", mustWork=TRUE))' validate "$fsf" || exit $?
  # Older Bash can return from a successful background function without
  # running its EXIT trap. Publish the receipt and release the lock here.
  finish_feat 0
}
