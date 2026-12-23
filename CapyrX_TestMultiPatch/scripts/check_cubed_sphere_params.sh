#!/bin/bash
# Pass the one-rank launch command as arguments. The convergence series
# exercises the unmodified 40/30 control.
set -eu

control="$(dirname "$0")/../par/conv_it0_cs_40.par"
launch=("$@")

expect_rejection() {
    local angular=$1 radial=$2 reason=$3
    local name="cs_invalid_${angular}_${radial}"
    sed -E "s/^(CapyrX_MultiPatch::angular_cells[[:space:]]*=).*/\1 $angular/
            s/^(CapyrX_MultiPatch::radial_cells[[:space:]]*=).*/\1 $radial/" \
        "$control" > "$name.par"
    echo 'CarpetX::verbose = yes' >> "$name.par"
    # Cactus reports errors on both streams, but MPI abort can truncate either copy.
    local expected="Invalid Cubed sphere wedge including ghost zones ($reason). "
    expected+="Got angular_cells=$angular, radial_cells=$radial,"
    if "${launch[@]}" "$name.par" > "$name.out" 2> "$name.err"; then
        echo "FAILURE: $name exited successfully despite invalid parameters" >&2
    elif grep -aFq 'ScheduleTraverseGH iteration 0 CCTK_BASEGRID' "$name.out" "$name.err"; then
        echo "FAILURE: $name reached base-grid setup" >&2
    elif ! grep -aFq "$expected" "$name.out" "$name.err"; then
        echo "FAILURE: $name did not report the expected error: $expected" >&2
    else
        return 0
    fi
    cat "$name.out" "$name.err" >&2
    exit 1
}

expect_rejection 20 15 "nonpositive square-root argument"
expect_rejection 10 40 "nonpositive square-root argument"
expect_rejection 80 15 "collapsed radial layer"
expect_rejection 20 30 "singular or folded radial map"
expect_rejection 20 45 "singular or folded radial map"
