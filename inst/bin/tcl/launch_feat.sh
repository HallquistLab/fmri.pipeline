# Some FSLTCLSH wrappers forward unquoted $*. Keep the script path and all
# original arguments out of that wrapper's command line.
export FMRI_FEAT_SCRIPT="$0" FMRI_FEAT_ARGC="$#"
i=0
for arg do
    export "FMRI_FEAT_ARG_$i=$arg"
    i=$((i + 1))
done

exec "$FSLTCLSH" /dev/stdin <<'TCL'
set argv0 $env(FMRI_FEAT_SCRIPT)
set argc $env(FMRI_FEAT_ARGC)
set argv {}
for {set i 0} {$i < $argc} {incr i} {
    lappend argv $env(FMRI_FEAT_ARG_$i)
    unset env(FMRI_FEAT_ARG_$i)
}
unset env(FMRI_FEAT_SCRIPT) env(FMRI_FEAT_ARGC)
source $argv0
TCL
