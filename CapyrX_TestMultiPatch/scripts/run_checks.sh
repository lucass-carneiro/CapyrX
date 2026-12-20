#!/usr/bin/env bash
#
# run_checks.sh -- the CapyrX_TestMultiPatch interpatch regression battery.
#
# Runs an ENUMERATED list of par-file cells with the built binary and feeds each
# one to the analytic checker that can judge it. Hand-invokable and
# CI-invokable; no Cactus-testsuite coupling. It does NOT build -- an existing
# binary is required (building is the operator's responsibility).
#
# ---------------------------------------------------------------------------
# THE MATRIX -- 69 runs plus 3 triplet checks + 11 convergence series = 83
# verdicts, enumerated below in MATRIX[], never computed as a product. A product
# is how a matrix comes to run 12 of its 300 cells and exit 0; every cell here is
# written out, and every cell that does not reach a verdict is REPORTED, not
# skipped.
#
#   colour  3 pars x slave_overlap {no,yes} x {1 rank, 2 ranks}   = 12  -> check_color.py
#   owner   2 llama pars (owner marker), 1 rank                    =  2  -> check_color.py --owner
#   nan     12 nan_*.par (10 cubed_sphere + 2 llama), 1 rank      = 12  -> check_nan_test.py
#   smooth  smooth_{z,p,o}_{neumann,linextrap,none}, 1 rank       =  9  -> check_smooth_test.py
#                                                                          (3 triplet checks)
#   sconv   llama_smooth_{16,32,64}, 1 rank                        =  3  -> check_smooth_conv.py
#                                                                          (1 convergence series: R1/R2 order)
#   wconv   llama_wave_{16,32,64}, 1 rank                           =  3  -> check_wave_conv.py
#                                                                          (1 convergence series: evolution self-conv + R1 seam)
#   abconv  {llama,tb06}_ab_wave_{16,32,64}, 1 rank                 =  6  -> check_ab.py
#                                                                          (1 A/B series: isolate central-cube coupling)
#   amr     llama_amr_32 (cube-only AMR structure), 1 rank          =  1  -> check_amr.py
#   amrconv llama_amr_conv_{32,64} + llama_amr_uni_{32,64}, 1 rank   =  4  -> check_amr_conv.py
#                                                                          (1 convergence series: AMR-vs-dedicated-unigrid order, pinned dt)
#   bssnconv llama_bssn_{16,32,64}, 1 rank                            =  3  -> check_bssn_conv.py
#                                                                          (2 convergence series: gauge-wave ||ham||/||mom|| order + R1/R2 seam,
#                                                                           at 16/32/64 and, sized for CI, at 16/32)
#   normconv conv_it0_{cs,tb06,llama,tc}_*, conv_wave_llama_*, 1 rank =  14 -> check_norm_conv.py
#                                                                          (5 convergence series: it-0 interpolation and derivative
#                                                                           orders on four patch systems, Llama WaveToy evolution order)
#
# The 2-rank cells run, and they are not the 1-box-per-patch layout that aborts
# in MPI_Alltoallv. That abort (CarpetX/src/interpolate.cxx, the
# `recvbuf.size() != (nvars+1)*npoints` check after the Alltoallv) needs ONE
# AMReX box per patch, and none of the three colour pars produces that at
# nranks > 1: CarpetX::refine_grid_layout (default yes) re-chops each patch's
# box until there is one per rank. Therefore:
#
#   * DO NOT add `CarpetX::refine_grid_layout = no` (or
#     `amr.refine_grid_layout=0` through CarpetX::amrex_parameters) to any
#     multi-rank cell. That one setting is the reproducer for the upstream
#     bug, so a cell carrying it is a regression test for that bug, not a
#     cell of this battery. A cell carrying the CarpetX keyword is REFUSED
#     below rather than run; the amrex_parameters form is not detected.
#   * A cell's box layout is READ OUT OF ITS LOG ("level L: N boxes", one line
#     per patch per regrid) and printed in the summary. It is never asserted
#     from the par file -- asserting it from the par file is what made the
#     2-rank blocker look fixed for four weeks.
#
# ---------------------------------------------------------------------------
# VERDICTS AND THE RUNNER'S EXIT CODE
#
#   PASS        the cell ran and matched the expectation recorded next to it
#   DRIFT       the cell ran and disagreed with that expectation. NOT
#               automatically a bug: the expectations are recorded
#               measurements, so a drift means "a number this battery pins has
#               moved -- decide whether that is the fix working or a
#               regression". It is never green.
#   REGRESSION  a checker reported incorrect interpatch data where correct data
#               is expected
#   CANNOT-RUN  the run aborted, the TSV is missing, the checker could not run,
#               or the checker validated ZERO rows
#   REFUSED     the cell's configuration is outside this battery (see the
#               refine_grid_layout rule above); nothing was launched
#   DROPPED     the cell was excluded by RANKS= or CELLS=. Named in the summary
#               and counted in the OVERALL line, never silent.
#
#   exit 0  every planned cell ran and passed
#   exit 1  at least one REGRESSION or DRIFT
#   exit 2  no regression, but at least one cell COULD NOT RUN or was REFUSED
#           -- the battery's coverage is not what it claims, so its green cells
#           are not a result
#   1 takes precedence over 2 as the headline because it is the strongest,
#   most actionable signal; both are CI failures. A run narrowed with RANKS= or
#   CELLS= can still exit 0, but the OVERALL line always states how many cells
#   it covered -- CI must run the default matrix.
#
# ---------------------------------------------------------------------------
# WHAT THE CHECKERS CANNOT DO. Stated here so it is not discovered later.
#
#  check_color.py
#   * It ports the production get_owner_patch, so a tie-break bug in that
#     function passes on both sides of the comparison. The circularity is real
#     and is conceded, not papered over.
#   * Its vacuous-pass guard is `checked == 0 => exit 2` plus a threshold on the
#     FRACTION of rows with no coords match. A join that silently drops, say,
#     30 % of its rows still passes. That is why this runner pins the
#     checked-row COUNT per cell (the `rows=` column) instead of trusting the
#     guard.
#   * It has no --slave-overlap mode. With slave_overlap = yes a slaved
#     interior cell legitimately holds another patch's marker, which its
#     own-interior test flags by construction -- so the slave-on colour cells
#     EXPECT exit 1, and their gate is the flagged-cell count, not the exit
#     code. The set-level differential against the pre-fix column lives in
#     evidence/fix/c1/, not here.
#   * --owner mode (the Llama cells): the owner marker is 1 + patch on every
#     valid cell, so an order-4 interpatch SYNC returns a face ghost its donor's
#     exact integer. The teeth are the single-donor face ghosts (<=1 axis out of
#     range) and the valid cells; a cube corner/edge ghost (>=2 axes out) is
#     covered by two or three donors at once, so its order-4 value legitimately
#     blends -- those are filed informational, not failures. The `rows=` count
#     still pins the join, same as colour.
#
#  check_nan_test.py
#   * It has NO could-not-run exit code at all: an empty join reads as "no leak"
#     and exits 0. This runner therefore treats `rows checked == 0` as
#     CANNOT-RUN for every kind, and pins the row count per cell.
#   * The leak threshold is interpolation order 1 -- not 0, and not 2. Its old
#     corner-priority bug, which made order 2 look like the threshold, is
#     fixed.
#
#  check_smooth_test.py
#   * exit 1 = "Channel 1 is LIVE" is the EXPECTED POSITIVE, not a failure.
#     Only exit 2 (strict-interior invariant violated, i.e. the A/B premise is
#     broken, or the checker could not run) is a real failure.
#   * Its interior-invariant guard SKIPS ITSELF, printing one line, if it cannot
#     recover angular_cells/radial_cells from the par file -- and the exit code
#     does not change. This runner reads that line and calls a SKIPPED guard
#     CANNOT-RUN.
#   * The one_over_r field is singular at the origin, so the `o` triplet carries
#     a small number of non-finite cells the checker skips rather than flags.
#
#  check_smooth_conv.py
#   * It reads `test_data` (the raw synced field u) and recomputes the exact
#     field itself, rather than the thorn's `interp` field, so the check does
#     not depend on the thorn's own error routine.
#   * It measures ONLY single-donor FACE ghosts (exactly one index axis out of
#     the patch's interior range). Overset corner/edge ghosts (>=2 axes out)
#     blend 2-3 donors at order 4 and are excluded, as in the owner test.
#   * The PASS floor is interpolation_order + 0.5 = 4.5, not 4: CarpetX's
#     interpolation_order=4 is a degree-4 (5-point) stencil, so the interpatch
#     fill error is O(h^5). R2 (cube<->wedge) empirically super-converges (~5.5);
#     the floor does not penalise that. A one-sided floor, no upper bound.
#   * exit 1 is a real FAILURE here (order below floor, or a dropped R2 donor),
#     unlike the smooth triplets where exit 1 is the expected positive.
#
# ---------------------------------------------------------------------------
# STREAMS: the two are kept SEPARATE (<id>.run.out / <id>.run.err) and must
# stay that way. A CCTK warning can land on BOTH: the flesh sends it to stderr
# when its level <= warning_level (default 1) and to stdout when its level <=
# logging_level -- which the -L3 below raises to 3 -- or, on any non-root rank,
# whenever level <= warning_level (Cactus/src/main/WarnLevel.c). So under -L3
# levels 0 and 1 appear twice while 2 and 3 are stdout-only, and the two copies
# are not even byte-identical (mpiexec pty-forwards rank 0's stdout, so Cactus
# bolds the stdout copy and not the stderr one). A merged log can therefore be
# neither stream-attributed nor de-duplicated, and its duplicated lines read as
# twice the evidence. (The Python checkers below keep 2>&1 on purpose: they are
# single-stream, and only their exit code and their stdout RESULT line are ever
# consumed.)
#
# LAUNCHER: derived from the binary's own resolved libmpi
# (<libmpi dir>/../bin/mpiexec), not from $PATH. On the machine this battery was
# written on, $PATH's mpiexec is Open MPI 4.1.6 while the binary links 5.0.5;
# that mismatch is harmless-looking at one rank and is the first thing a 2-rank
# cell hits. Set MPIEXEC=... to override, MPIEXEC=none to exec directly (1 rank
# only).
#
# ---------------------------------------------------------------------------
# Environment overrides:
#   CACTUS_SIM   path to the cactus binary   (default: <repo>/../../../exe/cactus_sim)
#   EXE_DIR      dir to run in / write output (default: dir of CACTUS_SIM)
#   RANKS        rank axis for the colour cells   (default: "1 2")
#   NRANKS       deprecated alias: NRANKS=n means RANKS="n"
#   CELLS        space-separated cell ids to run  (default: all)
#   MPIEXEC      launcher, or "none" for a direct exec
#   MPI_ARGS     launcher placement flags   (default: --map-by socket --bind-to socket)
#   SKIP_RUN=1   skip the cactus runs and check whatever output already exists
#                (use to re-check, or to point perturbed TSVs at the checkers).
#                A cell with no output is CANNOT-RUN, not skipped -- narrow the
#                matrix with CELLS= if that is what you mean.
#
set -uo pipefail
shopt -s nullglob

# =============================== THE RUN LIST ================================
# MATRIX rows: id | kind | par (basename, no .par) | slave | nranks | expect
# (the array is MATRIX, not CELLS: CELLS is the environment override that
#  selects a subset of it, and an array of that name would shadow it.)
#
# expect := <checker exit code>[:<KIND>=<count>[,<KIND>=<count>...]][:rows=<n>]
#   KIND is matched against the checker's own "=== KIND (N) ===" headings.
#   Every count here is a RECORDED MEASUREMENT with a source, not a derivation:
#     colour rows= / OWN-*-MISMATCH   : measured 2026-08-25 at CarpetX 4e50b591,
#                                       CapyrX 58e2060, evidence/fix/c1/. The
#                                       1-rank slave-on numbers are unchanged
#                                       from B10 and the 2086 / 2728 slaved sets
#                                       are the ones [P6] measured
#     nan LEAK-CROSS-PATCH            : mp_noise.md Part C, re-measured at every
#                                       Phase-B commit
#     smooth cross-patch cell count   : mp_noise.md's per-field table (Part B) --
#                                       see the note above SMOOTH_TRIPLETS
# A count that moves is a DRIFT, and the runner says so rather than deciding for
# you which direction is good.
MATRIX=(
  # ---- colour, 1 rank, slave off: the correctness gate ----------------------
  "color|color|color|no|1|0:rows=23491"
  "color_ghost|color|color_ghost|no|1|0:rows=75816"
  "color_ghost_overlap|color|color_ghost_overlap|no|1|0:rows=161875"
  # ---- colour, 1 rank, slave on: exit 1 BY CONSTRUCTION (see the header) ----
  "color_slave|color|color|yes|1|1:OWN-INTERIOR-MISMATCH=2086:rows=23491"
  "color_ghost_slave|color|color_ghost|yes|1|1:OWN-INTERIOR-MISMATCH=2728:rows=75816"
  "color_ghost_overlap_slave|color|color_ghost_overlap|yes|1|1:OWN-INTERIOR-MISMATCH=8006,OWN-OVERLAP-MISMATCH=39736:rows=161875"
  # ---- colour, 2 ranks: chopped layout, so the Alltoallv abort cannot fire --
  # These counts are NOT the 1-rank ones and must not be copied from them: the
  # chopped layout gives each patch more boxes, a cell appears once per box that
  # holds it, and that multiplicity is part of the count. color_ghost is the
  # exception -- it is already 16 boxes on six patches and 8 on the seventh at
  # ONE rank, so two ranks add no boxes and its counts do not move.
  # Measured 2026-08-25, evidence/fix/c1/.
  "color_n2|color|color|no|2|0:rows=29406"
  "color_ghost_n2|color|color_ghost|no|2|0:rows=75816"
  "color_ghost_overlap_n2|color|color_ghost_overlap|no|2|0:rows=183750"
  "color_slave_n2|color|color|yes|2|1:OWN-INTERIOR-MISMATCH=2186:rows=29406"
  "color_ghost_slave_n2|color|color_ghost|yes|2|1:OWN-INTERIOR-MISMATCH=2728:rows=75816"
  "color_ghost_overlap_slave_n2|color|color_ghost_overlap|yes|2|1:OWN-INTERIOR-MISMATCH=8202,OWN-OVERLAP-MISMATCH=40800:rows=183750"
  # ---- Llama ownership, 1 rank: the owner marker (not the two-digit colour) --
  # The Llama Check_Parameters guard forbids interpolation_order 0, at which the
  # colour markers blend to a non-integer; the owner field (1 + patch, constant
  # per patch) survives the mandated order-4 SYNC. Checked with --owner. slave
  # off is the only legal Llama config (the guard rejects slave_overlap = yes),
  # so there is no slave cell here. Counts measured 2026-10-07, this machine,
  # 1 rank. 160 of the checked rows are overset cube corner/edge ghosts (2-3 axes
  # out of range) whose order-4 stencil legitimately spans patches -- the checker
  # files those as informational, not failures.
  "llama_color|owner|llama_color|no|1|0:rows=43681"
  "llama_color_ghost|owner|llama_color_ghost|no|1|0:rows=114920"
  # ---- NaN injection: the leak threshold is order 1 ------------------------
  "nan_dirichlet_ghost|nan|nan_dirichlet_ghost|no|1|0:rows=23491"
  "nan_neumann_ghost_and_interior|nan|nan_neumann_ghost_and_interior|no|1|0:rows=23491"
  "nan_neumann_interior|nan|nan_neumann_interior|no|1|0:rows=23491"
  "nan_neumann_ghost_overlap|nan|nan_neumann_ghost_overlap|no|1|0:rows=161875"
  "nan_neumann_ghost_overlap_order4|nan|nan_neumann_ghost_overlap_order4|no|1|0:rows=161875"
  "nan_neumann_interior_overlap_order0|nan|nan_neumann_interior_overlap_order0|no|1|0:LEAK-CROSS-PATCH=0:rows=161875"
  "nan_neumann_interior_overlap_order1|nan|nan_neumann_interior_overlap_order1|no|1|1:LEAK-CROSS-PATCH=1104:rows=161875"
  "nan_neumann_interior_overlap_order2|nan|nan_neumann_interior_overlap_order2|no|1|1:LEAK-CROSS-PATCH=1512:rows=161875"
  "nan_neumann_interior_overlap_order3|nan|nan_neumann_interior_overlap_order3|no|1|1:LEAK-CROSS-PATCH=2208:rows=161875"
  "nan_neumann_interior_overlap_order4|nan|nan_neumann_interior_overlap_order4|no|1|1:LEAK-CROSS-PATCH=3312:rows=161875"
  # ---- NaN injection, Llama: order 4 only (the guard forbids order < 4) ------
  # The Llama Check_Parameters guard pins interpolation_order >= 4, so the leak
  # threshold cannot be swept here the way the cubed_sphere cells above do; order
  # 4 is the only legal order and it is >= the established order-1 threshold.
  #   * ghost injection    : the injection site is never a valid interpolation
  #                          donor, so SYNC cannot carry the NaN across any seam
  #                          -- zero leak, exit 0 (the isolation case).
  #   * interior injection : the injected last-interior radial row IS a donor, so
  #                          an order-4 stencil bridges two abutting wedges'
  #                          injected rows across their shared angular edge --
  #                          LEAK-CROSS-PATCH by construction, exit 1 (expected),
  #                          same mechanism as cubed_sphere's order-4 cell (3312).
  # Counts measured 2026-10-08, this machine, 1 rank (R=1, outer=4, angular=16,
  # radial=16, cartesian_ncells=16, overlap=2, ghost=3, one box per patch).
  "llama_nan_ghost|nan|llama_nan_ghost|no|1|0:rows=129033"
  "llama_nan_interior|nan|llama_nan_interior|no|1|1:LEAK-CROSS-PATCH=3456:rows=129033"
  # ---- smooth-field Channel-1 A/B, three fields x three outer BCs ----------
  # Checked as triplets (see SMOOTH_TRIPLETS); the per-leg expect is unused.
  "smooth_z_neumann|smoothleg|smooth_z_neumann|no|1|-"
  "smooth_z_linextrap|smoothleg|smooth_z_linextrap|no|1|-"
  "smooth_z_none|smoothleg|smooth_z_none|no|1|-"
  "smooth_p_neumann|smoothleg|smooth_p_neumann|no|1|-"
  "smooth_p_linextrap|smoothleg|smooth_p_linextrap|no|1|-"
  "smooth_p_none|smoothleg|smooth_p_none|no|1|-"
  "smooth_o_neumann|smoothleg|smooth_o_neumann|no|1|-"
  "smooth_o_linextrap|smoothleg|smooth_o_linextrap|no|1|-"
  "smooth_o_none|smoothleg|smooth_o_none|no|1|-"
  # ---- Llama smooth-field interpatch CONVERGENCE (R1/R2), 1 rank -------------
  # Three resolutions (N = angular = radial = cube ncells, doubled) of one Llama
  # standing-wave run; the legs only RUN here and are judged together by the
  # SMOOTH_CONV series below (like the smooth triplets). The field is the standing
  # wave, never the parabola (order-4 interpolation reproduces a quadratic
  # exactly, giving no signal). The par files set out_tsv_vars = vertex_coords +
  # test_data, so the (now variable-filtered) 3d TSV writes only those two groups;
  # the checker reads the 1-var test_data TSV.
  "llama_smooth_16|smoothconvleg|llama_smooth_16|no|1|-"
  "llama_smooth_32|smoothconvleg|llama_smooth_32|no|1|-"
  "llama_smooth_64|smoothconvleg|llama_smooth_64|no|1|-"
  # ---- Llama WaveToy evolution self-CONVERGENCE (R1/R2 under evolution), 1 rank
  # Three resolutions of one Gaussian-pulse Llama WaveToy evolution to t=2.0; the
  # legs only RUN here and are judged together by the WAVE_CONV series below. Each
  # leg evolves a Gaussian blob out through the cube<->wedge and wedge<->wedge
  # seams to the lin-extrap outer BC. out_tsv (3d) dumps every group at it0 and the
  # final iteration (itlast=4N); the waveconvleg handler prunes each leg to just
  # the final-iteration phi + coords the checker reads.
  "llama_wave_16|waveconvleg|llama_wave_16|no|1|-"
  "llama_wave_32|waveconvleg|llama_wave_32|no|1|-"
  "llama_wave_64|waveconvleg|llama_wave_64|no|1|-"

  # ---- Llama vs Thornburg06 A/B (isolate the central-cube coupling), 1 rank
  # Step 12. Each pair (llama_ab_wave_N, tb06_ab_wave_N) evolves the SAME six
  # Thornburg wedges from the same Gaussian-shell data with a pinned dt; the only
  # difference is the wedge inner face (cube-fed interpatch vs physical BC). The
  # legs only RUN here and are judged together by the AB_CONV series below. The
  # abconvleg handler prunes each leg to its final-iteration state + coords.
  "llama_ab_wave_16|abconvleg|llama_ab_wave_16|no|1|-"
  "llama_ab_wave_32|abconvleg|llama_ab_wave_32|no|1|-"
  "llama_ab_wave_64|abconvleg|llama_ab_wave_64|no|1|-"
  "tb06_ab_wave_16|abconvleg|tb06_ab_wave_16|no|1|-"
  "tb06_ab_wave_32|abconvleg|tb06_ab_wave_32|no|1|-"
  "tb06_ab_wave_64|abconvleg|tb06_ab_wave_64|no|1|-"
  # ---- Llama cube-only AMR (Phase D, Step 13), 1 rank -----------------------
  # One Llama WaveToy run (N=32) with a second refinement level added by BoxInBox
  # inside the cube only. check_amr.py reads the state TSV's `level` column and
  # requires the cube (patch 0) to carry a level-1 band while all six wedges
  # (patches 1-6) stay unigrid (level 0). The run itself is the "ghosts re-filled
  # after regrid" gate: poison_undefined_values = yes aborts on any interpatch
  # ghost the regrid repair failed to re-fill, so a clean exit 0 means repair
  # ran. N=32 (not 16) because the cube's interpatch donor zone -- ~(patch_overlap
  # + ghost_width + stencil) cells inward of r=R -- is too deep at N=16 to leave
  # room for a refined region that both refines AND clears CarpetX's C-AMR2
  # contract. Rows measured 2026-10-09, this machine, 1 rank (final-iteration
  # cells over all 7 patches and both levels).
  "llama_amr_32|amr|llama_amr_32|no|1|0:WEDGE-OVER-LEVEL0=0:rows=1114791"
  # ---- Llama cube-AMR CONVERGENCE (Phase D, Step 14), 1 rank ----------------
  # Two cube-AMR bases (N = 32, 64) evolved to t = 2.0, each differenced against a
  # DEDICATED unigrid run at the same base (llama_amr_uni_32 / llama_amr_uni_64).
  # The legs only RUN here; the AMR_CONV series below judges them together via
  # check_amr_conv.py (order of ||phi_AMR - phi_unigrid|| across the two bases,
  # globally and in the refinement-boundary and cube<->wedge seam bands). The
  # amrconvleg handler prunes each leg to its final-iteration state + coords.
  # itlast is 8N here (256, 512) with a PINNED dt = dtfac*dx_cube/2: the AMR and
  # the dedicated unigrid use the SAME pinned dt, so both reach t = 2.0 regardless
  # of the grid geometry. (The old design reused llama_wave_{32,64} with auto dt;
  # on the equiangular grid the unigrid's auto dt is wedge-limited, so it reached
  # t = 1.333 not t = 2.0 and the A/B difference became a non-converging O(1)
  # constant. The dedicated pinned-dt unigrid fixes this and leaves WAVE_CONV
  # untouched.)
  "llama_amr_conv_32|amrconvleg|llama_amr_conv_32|no|1|-"
  "llama_amr_conv_64|amrconvleg|llama_amr_conv_64|no|1|-"
  "llama_amr_uni_32|amrconvleg|llama_amr_uni_32|no|1|-"
  "llama_amr_uni_64|amrconvleg|llama_amr_uni_64|no|1|-"
  # ---- Llama BSSN gauge-wave constraint CONVERGENCE (Phase E, Step 17), 1 rank
  # Three resolutions of one gauge-wave BSSN evolution to t=2.0; the legs only RUN
  # here and are judged together by the BSSN_CONV series below. The gauge wave is an
  # exact vacuum solution (continuum ham/mom == 0), so ||ham||/||mom|| IS the
  # truncation error and converges to zero at the evolution order. out_tsv dumps
  # ham, mom and vertex_coords at it0 and the final iteration (itlast=2N); the
  # bssnconvleg handler prunes each leg to just the final-iteration ham/mom/coords.
  "llama_bssn_16|bssnconvleg|llama_bssn_16|no|1|-"
  "llama_bssn_32|bssnconvleg|llama_bssn_32|no|1|-"
  "llama_bssn_64|bssnconvleg|llama_bssn_64|no|1|-"
  # ---- iteration-0 interpolation and derivative CONVERGENCE, 1 rank ---------
  # Three resolutions per patch system of CapyrX_TestMultiPatch's standing wave
  # with conv_norms = yes; the legs only RUN here and are judged together by the
  # NORM_CONV series below.
  "conv_it0_cs_40|normconvleg|conv_it0_cs_40|no|1|-"
  "conv_it0_cs_80|normconvleg|conv_it0_cs_80|no|1|-"
  "conv_it0_cs_120|normconvleg|conv_it0_cs_120|no|1|-"
  "conv_it0_tb06_20|normconvleg|conv_it0_tb06_20|no|1|-"
  "conv_it0_tb06_40|normconvleg|conv_it0_tb06_40|no|1|-"
  "conv_it0_tb06_80|normconvleg|conv_it0_tb06_80|no|1|-"
  "conv_it0_llama_40|normconvleg|conv_it0_llama_40|no|1|-"
  "conv_it0_llama_80|normconvleg|conv_it0_llama_80|no|1|-"
  "conv_it0_llama_120|normconvleg|conv_it0_llama_120|no|1|-"
  "conv_it0_tc_40|normconvleg|conv_it0_tc_40|no|1|-"
  "conv_it0_tc_80|normconvleg|conv_it0_tc_80|no|1|-"
  "conv_it0_tc_160|normconvleg|conv_it0_tc_160|no|1|-"
  # ---- Llama WaveToy exact-error CONVERGENCE, 1 rank -------------------------
  # CapyrX_WaveToy_SecondOrder's Gaussian at N = 20, 40 to t = 1, with CarpetX's
  # norms of the exact-solution error; judged by the NORM_CONV series below.
  "conv_wave_llama_20|normconvleg|conv_wave_llama_20|no|1|-"
  "conv_wave_llama_40|normconvleg|conv_wave_llama_40|no|1|-"
)
# field | neumann-cell | linextrap-cell | none-cell | expected exit | expected
# cross-patch cell count. Exit 0 (inert) and 1 (LIVE) are both PASS for the
# CHECKER; the pinned pair below is the recorded state, and a departure from it
# is a DRIFT.
# The cross-patch counts are per FIELD and are not all the same number: 1512
# for parabola and one_over_r, 1488 for z_global, which undercounts by 24 cells
# (~1.6 %) in an equatorial blind spot where the field's own gradient vanishes.
# They come from mp_noise.md's per-field table, not from its prose summary --
# "1488-1512" and "1488/1512" appear in that file's headline sentences and in a
# memory index, and pinning 1488 for all three off those sentences is what this
# battery's first run caught.
SMOOTH_TRIPLETS=(
  "smooth_z|smooth_z_neumann|smooth_z_linextrap|smooth_z_none|1|1488"
  "smooth_p|smooth_p_neumann|smooth_p_linextrap|smooth_p_none|1|1512"
  "smooth_o|smooth_o_neumann|smooth_o_linextrap|smooth_o_none|1|1512"
)
# series | leg-N1 | leg-N2 | leg-N3 | expected check exit | expected rows checked.
# check_smooth_conv.py reads the three legs' test_data TSVs, fits the interpatch
# ghost-error order separately on the cube<->wedge (R2) and wedge<->wedge (R1)
# seams, and PASSES (exit 0) iff both finest-pair orders clear the floor
# interpolation_order + 0.5 = 4.5. Exit 1 = a family fell below the floor or an R2
# donor dropped; exit 2 = could not run. The rows count (sum of R1+R2 face ghosts
# over the three resolutions) pins the join, same role as the colour `rows=`.
# Measured 2026-10-08, this machine, 1 rank (R=1, outer=4, overlap=2, order 4,
# ghost 3, k=0.2 standing wave): R2 order ~5.53, R1 order ~5.01.
SMOOTH_CONV=(
  "llama_smooth|llama_smooth_16|llama_smooth_32|llama_smooth_64|0|979416"
)
# Expected rows "-" leaves the count unpinned, as for the full wave, A/B, AMR and
# BSSN series: their counts moved by up to 0.04 % with unchanged orders, since
# check_bssn_conv.py counts every box's copy of a vertex and roundoff assigns the
# vertices that lie exactly on an ownership boundary. Each checker still refuses
# too few rows.
# series | leg-N1 | leg-N2 | leg-N3 | expected check exit | expected rows checked.
# check_wave_conv.py reads the three legs' final-iteration `state` TSVs and fits
# the Richardson SELF-convergence order of the evolved phi (no exact solution)
# globally and separately in a cube<->wedge (R2) band, a wedge<->wedge (R1)
# diagonal band, and the interior; the R1 gate is the seam-band vs interior-band
# residual ratio (bounded and not growing across the two pairs). PASS (exit 0) iff
# the global + both seam orders clear their floors and the seam ratios stay
# bounded. The rows count is the coincident-point join size, same role as above.
# Re-measured 2026-10-13 on the EQUIANGULAR Llama grid (wedges + Thornburg06), this
# machine, 1 rank (R=1, outer=4, overlap=2, order 4, ghost 3, Gaussian sigma=0.5 at
# the origin, t=2.0): global order 3.928, R2 3.961, R1 3.920; seam ratios bounded
# and not growing. The coincident-point join grew 27989->40097 because the
# equiangular wedge vertices nest exactly across the 2:1 refinement (more coarse
# vertices coincide with fine ones); the orders are unchanged. (Pre-equiangular:
# rows 27989, global ~4.10, R2 ~4.29, R1 ~4.21.)
WAVE_CONV=(
  "llama_wave|llama_wave_16|llama_wave_32|llama_wave_64|0|-"
)
# series | llama-N1 | llama-N2 | llama-N3 | tb06-N1 | tb06-N2 | tb06-N3 |
#   expected check exit | expected rows checked.
# check_ab.py reads the three Llama and three Thornburg06 final-iteration `state`
# TSVs, joins each resolution's shared wedge vertices by global coordinate, and
# buckets the difference phi_Llama - phi_Thornburg06 by radius. PASS (exit 0) iff
# (a) the inner band r in [r0, 1.6] holds an O(1) difference (the cube coupling is
# exercised -- the test's teeth) and (b) the outer band r in [2.5, outer] is at
# roundoff or CONVERGES with resolution (the inner-face difference's numerical
# precursor dies away -- no persistent cube-only signal leaking outward). The rows
# count is the joined-vertex total over the three resolutions.
# Measured 2026-10-12, this machine, 1 rank (R=1, outer=4, overlap=2, order 4,
# ghost 3, Gaussian shell sigma=0.25 at r=2.5, pinned dt, t=2.0, dissipation off).
# Re-pinned on the EQUIANGULAR grid: both systems now use equiangular wedges
# (Llama f53e2d7, Thornburg06 this change), so the two grids share wedge vertices
# again (2812296 joined vs only 711 when Thornburg06 was still gnomonic). The A/B
# physics is unchanged: inner O(1) (5.97e-3), far isolated (7.36e-8, order 3.57).
AB_CONV=(
  "llama_ab|llama_ab_wave_16|llama_ab_wave_32|llama_ab_wave_64|tb06_ab_wave_16|tb06_ab_wave_32|tb06_ab_wave_64|0|-"
)
# series | amr-N1 | amr-N2 | uni-N1 | uni-N2 | expected check exit | expected rows.
# check_amr_conv.py differences each cube-AMR run against the unigrid run at the
# same base (level-0 coincident vertices, t = 2.0) and fits the order of
# ||phi_AMR - phi_unigrid|| across N = 32, 64, globally and in the
# refinement-boundary (level-0/level-1 interface at |coord| ~ 0.4) and cube<->wedge
# seam bands. PASS (exit 0) iff the global order clears --order-floor, both boundary
# bands clear --seam-order-floor, and the coarse global RMS is above --min-signal
# (so the AMR actually changed the solution -- the teeth). The unigrid legs are the
# DEDICATED llama_amr_uni_32/64 runs (pinned dt matching the AMR runs), NOT the
# WAVE_CONV llama_wave runs: on the equiangular grid llama_wave's auto dt is
# wedge-limited and lands at t = 1.333, a time mismatch that made the difference a
# non-converging O(1) constant. The rows count is the coincident level-0 point
# total over both bases.
# Measured 2026-10-12, this machine, 1 rank (R=1, outer=4, overlap=2, order 4,
# ghost 3, prolongation_order=5, radius-0.4 BoxInBox cube, Gaussian sigma=0.5 at
# origin, EQUIANGULAR grid, pinned dt, t=2.0): rows=2923818, global order 3.922,
# refinement-boundary 4.209, cube<->wedge 4.092.
# KEY: this needs CarpetX::prolongation_order = 5 in the AMR par files. At the
# CarpetX default (prolongation_order = 1, linear) the coarse-fine interface is only
# O(h^2) and the measured order collapses to ~2.3 (global 2.29, refine 2.19, seam
# 2.76) regardless of the FD/interpatch order -- the AMR analogue of the interpatch
# interpolation_order requirement.
AMR_CONV=(
  "llama_amr|llama_amr_conv_32|llama_amr_conv_64|llama_amr_uni_32|llama_amr_uni_64|0|-"
)
# series | leg-N1 | leg-N2 | leg-N3 | expected check exit | expected rows checked.
# check_bssn_conv.py reads the three legs' final-iteration ham TSVs (deriving the
# mom + vertex_coords companions), restricts each point to its owner patch, and
# fits the DIRECT convergence order of ||ham|| and ||mom|| (the gauge-wave continuum
# constraints are 0, so the norm is the truncation error) globally, in the
# causally-clean interior r < r1 - c*t, and in the cube<->wedge (R2) and
# wedge<->wedge (R1) seam bands. PASS (exit 0) iff the global/causal orders clear
# --order-floor, both seam orders clear --seam-order-floor, and the seam/interior
# norm ratio stays bounded and not growing. The rows count is the owner-point total
# over the three resolutions. Measured on the EQUIANGULAR Llama grid (commit
# f53e2d7); the evolution order is 4 (derivs_order 4 + RK4).
# Measured 2026-10-12, this machine, 1 rank (R=2, outer=6, overlap=2, order 4,
# ghost 3, equiangular wedge grid f53e2d7, gauge wave A=0.01 d=2, t=1.0, KO on):
# causal ham order 3.88, R2 cube<->wedge 3.62, R1 wedge<->wedge 3.72, interior 3.94
# (||mom|| orders 3.87-3.93); seam/interior ratios 0.68-0.76, growth < 1.32. The
# all-r global band (order 0.39) is outer-BC-contaminated and informational only --
# the radiative BC is inconsistent with a plane gauge wave, so the measurement is
# confined to the causally-clean interior r < 3.5 at t = 1.
# The second row is the CI-sized series: the same 16 and 32 legs without the
# 64 one (n3 = -), so the single pair is the gated pair. Measured 2026-12-15,
# this machine, 1 rank: causal ham order 3.784, R2 3.758, R1 3.809; seam ratio
# growth 1.07 / 1.04.
BSSN_CONV=(
  "llama_bssn|llama_bssn_16|llama_bssn_32|llama_bssn_64|0|-"
  "llama_bssn_ci|llama_bssn_16|llama_bssn_32|-|0|283135"
)
# series | comma-separated legs | check_norm_conv.py arguments | expected check
# exit | expected rows checked.
# check_norm_conv.py fits the order of each norm between consecutive legs and
# gates the finest pair on one-sided floors. For the it-0 series the rows count
# is the number of values in the four norms over the three legs, which depends
# only on the grids and conv_norms_outer_band; for the WaveToy series it is one
# norm row per leg.
#   it-0 floors: a degree-4 interpolation stencil gives O(h^5) ghost values, so
#   interp converges at 5 (floor 4.5). First derivatives converge at 4 (floor
#   3.0). Next to an interpatch face a second-derivative stencil divides the
#   O(h^5) ghost error by h^2, so the second-derivative max converges at 3
#   (floor 2.5) and its RMS, over a band of width ~h, at 3.5 (floor 3.0).
#   The cs and llama ladders stop at 120 to fit a CI runner's 16 GB: at 160 their
#   peaks are 19 and 14 GiB.
#   Measured 2026-12, this machine, 1 rank, finest pair (rms / max):
#     cs    interp face 4.98/4.95, edge 4.86/5.00, d1 3.93/4.17, d2 4.01/4.02
#     tb06  interp face 4.82/4.78, edge 6.71/5.91, d1 3.77/3.55, d2 3.76/3.85
#     llama interp face 4.91/4.99, edge 5.20/4.95, d1 3.91/3.95, d2 3.53/2.74
#     tc    interp face 4.77/4.90,                 d1 3.97/3.99, d2 3.99/3.42
#   The counts are identical at 2 ranks; the sums differ by < 1e-15 relative.
#   WaveToy: 4th-order FD + RK4, but next to a seam the RHS error is O(h^3) for
#   the same reason as the it-0 second derivatives, so the same floors: rms 3.0,
#   max 2.5. The Gaussian is off centre, because a centred one has no angular
#   derivatives on the wedges and cannot see the Jacobian-derivative terms.
#   Measured N = 20 -> 40: u 4.03/3.76, rho 4.08/3.90 (40 -> 80: u 4.12/3.77,
#   rho 4.23/3.72).
IT0_GATES="--gate interp_face_rms:4.5 --gate interp_face_max:4.5 --gate d1_rms:3.0 --gate d1_max:3.0 --gate d2_rms:3.0 --gate d2_max:2.5"
IT0_EDGE_GATES="--gate interp_edge_rms:4.5 --gate interp_edge_max:4.5"
NORM_CONV=(
  "conv_it0_cs|conv_it0_cs_40,conv_it0_cs_80,conv_it0_cs_120|--source thorn $IT0_GATES $IT0_EDGE_GATES|0|127484109"
  "conv_it0_tb06|conv_it0_tb06_20,conv_it0_tb06_40,conv_it0_tb06_80|--source thorn $IT0_GATES $IT0_EDGE_GATES|0|33131034"
  "conv_it0_llama|conv_it0_llama_40,conv_it0_llama_80,conv_it0_llama_120|--source thorn $IT0_GATES $IT0_EDGE_GATES|0|92837349"
  "conv_it0_tc|conv_it0_tc_40,conv_it0_tc_80,conv_it0_tc_160|--source thorn --n-param cartesian_ncells_j $IT0_GATES|0|37579956"
  "conv_wave_llama|conv_wave_llama_20,conv_wave_llama_40|--source carpetx --group capyrx_wavetoy_secondorder-error --par-dir PAR_DIR --gate u_error_rms:3.0 --gate u_error_max:2.5 --gate rho_error_rms:3.0 --gate rho_error_max:2.5|0|2"
)
# TSV group names emitted by each kind of run. The glob covers the per-rank
# files a multi-rank run writes (.p0000, .p0001, ...); the checkers take several
# TSVs and find each one's own coords/pre companion.
COLOR_TSV_GLOB="capyrx_testmultipatch-color.it000000.p*.tsv"
OWNER_TSV_GLOB="capyrx_testmultipatch-owner.it000000.p*.tsv"
NAN_TSV_GLOB="capyrx_testouterbc-nan_test.it000000.p*.tsv"
SMOOTH_TSV_GLOB="capyrx_testouterbc-smooth_test.it000000.p*.tsv"
SMOOTHCONV_TSV_GLOB="capyrx_testmultipatch-test_data.it000000.p*.tsv"
# After the waveconvleg handler prunes, only the final-iteration state survives, so
# this matches exactly one file per 1-rank leg.
WAVECONV_TSV_GLOB="capyrx_wavetoy-state.it*.p*.tsv"
# The AMR cell is NOT pruned: its state TSV holds it0 and the final iteration, and
# check_amr.py picks the final iteration itself (it reads the `level` column).
AMR_TSV_GLOB="capyrx_wavetoy-state.it*.p*.tsv"
# After the bssnconvleg handler prunes, only the final-iteration ham survives (plus
# its mom + vertex_coords companions, which the checker finds by name). The checker
# takes the ham TSV as its primary argument.
BSSNCONV_TSV_GLOB="canudax_bssnmol-ham.it*.p*.tsv"
# A norm-convergence leg writes one of these two: the thorn's conv_norms array,
# or CarpetX's norms of a group.
NORMCONV_THORN_GLOB="capyrx_testmultipatch-conv_norms.it000000.x.tsv"
NORMCONV_CARPETX_GLOB="norms/*.tsv"
# =============================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
THORN_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
PAR_DIR="$THORN_DIR/par"
CHECK_COLOR="$SCRIPT_DIR/check_color.py"
CHECK_NAN="$SCRIPT_DIR/check_nan_test.py"
CHECK_SMOOTH="$SCRIPT_DIR/check_smooth_test.py"
CHECK_SMOOTH_CONV="$SCRIPT_DIR/check_smooth_conv.py"
CHECK_WAVE_CONV="$SCRIPT_DIR/check_wave_conv.py"
CHECK_AB="$SCRIPT_DIR/check_ab.py"
CHECK_AMR="$SCRIPT_DIR/check_amr.py"
CHECK_AMR_CONV="$SCRIPT_DIR/check_amr_conv.py"
CHECK_BSSN_CONV="$SCRIPT_DIR/check_bssn_conv.py"
CHECK_NORM_CONV="$SCRIPT_DIR/check_norm_conv.py"

# scripts/../../../../exe  ==  <cactus>/exe
CACTUS_SIM="${CACTUS_SIM:-$(cd "$SCRIPT_DIR/../../../.." 2>/dev/null && pwd)/exe/cactus_sim}"
EXE_DIR="${EXE_DIR:-$(dirname "$CACTUS_SIM")}"
SKIP_RUN="${SKIP_RUN:-0}"
RANKS="${RANKS:-${NRANKS:-1 2}}"
CELLS_FILTER="${CELLS:-}"
MPI_ARGS="${MPI_ARGS:---map-by socket --bind-to socket}"

: "${OMP_NUM_THREADS:=8}"
: "${OMP_PLACES:=cores}"
: "${OMP_PROC_BIND:=close}"
export OMP_NUM_THREADS OMP_PLACES OMP_PROC_BIND

LOG_DIR="$EXE_DIR/run_checks_logs"
GEN_PAR_DIR="$EXE_DIR/run_checks_pars"

fail_early() { echo "run_checks.sh: $*" >&2; exit 2; }

[[ -x "$CACTUS_SIM" ]] || fail_early "cactus binary not found or not executable: $CACTUS_SIM (build it first, or set CACTUS_SIM)"
[[ -d "$EXE_DIR"    ]] || fail_early "output/run dir does not exist: $EXE_DIR (set EXE_DIR)"
for c in "$CHECK_COLOR" "$CHECK_NAN" "$CHECK_SMOOTH" "$CHECK_SMOOTH_CONV" "$CHECK_WAVE_CONV" "$CHECK_AB" "$CHECK_AMR" "$CHECK_AMR_CONV" "$CHECK_BSSN_CONV" "$CHECK_NORM_CONV"; do
  [[ -f "$c" ]] || fail_early "missing checker: $c"
done
mkdir -p "$LOG_DIR" "$GEN_PAR_DIR"

# ---- launcher ---------------------------------------------------------------
resolve_launcher() {
  if [[ "${MPIEXEC:-}" == none ]]; then LAUNCHER=none; return 0; fi
  if [[ -n "${MPIEXEC:-}" ]]; then
    command -v "$MPIEXEC" >/dev/null || fail_early "MPIEXEC='$MPIEXEC' not found"
    LAUNCHER="$MPIEXEC"; return 0
  fi
  local libmpi bindir
  libmpi=$(ldd "$CACTUS_SIM" 2>/dev/null | sed -n 's/.*libmpi\.so[^ ]* => \([^ ]*\).*/\1/p' | head -1)
  if [[ -n "$libmpi" ]]; then
    bindir=$(cd "$(dirname "$libmpi")/../bin" 2>/dev/null && pwd)
    if [[ -n "$bindir" && -x "$bindir/mpiexec" ]]; then LAUNCHER="$bindir/mpiexec"; return 0; fi
  fi
  LAUNCHER=$(command -v mpiexec) || fail_early "no mpiexec: cannot derive one from $CACTUS_SIM and none on \$PATH (set MPIEXEC)"
  echo "run_checks.sh: WARNING -- could not derive a launcher from the binary's libmpi;" >&2
  echo "               falling back to \$PATH's $LAUNCHER ($("$LAUNCHER" --version 2>&1 | head -1))." >&2
  echo "               A version mismatch with the binary's MPI shows up first in the multi-rank cells." >&2
}
LAUNCHER=""
[[ "$SKIP_RUN" == "1" ]] || resolve_launcher

# ---- result accumulation ----------------------------------------------------
declare -a SUMMARY=()
had_regression=0; had_cantrun=0
n_planned=0; n_ran=0; n_dropped=0; n_refused=0
declare -a DROPPED_IDS=()

record() {  # record <status> <id> <ranks> <boxes> <rc> <rows> <detail>
  local status="$1"
  case "$status" in
    REGRESSION|DRIFT)      had_regression=1 ;;
    CANNOT-RUN|REFUSED)    had_cantrun=1 ;;
  esac
  SUMMARY+=("$(printf '%-11s %-30s %-2s %-9s %-4s %-9s %s' \
    "$status" "$2" "$3" "$4" "$5" "$6" "$7")")
}

# ---- readers ----------------------------------------------------------------
# The box layout, read from the log and never from the par file. CarpetX prints
# one "level L: N boxes" line per patch per regrid.
boxes_of() {  # boxes_of <run.out> -> "l0:2x7" | "-"
  local f="$1"
  [[ -f "$f" ]] || { printf -- '-'; return; }
  sed 's/\x1b\[[0-9;]*m//g' "$f" \
    | sed -n 's/.*level \([0-9]\+\): \([0-9]\+\) boxes.*/\1 \2/p' \
    | sort | uniq -c \
    | awk '{printf "%sl%s:%sx%s", (NR>1?",":""), $2, $3, $1} END{if(NR==0) printf "-"}'
}
rows_of() {  # rows_of <check.log> -> checked-row count, or -1 if unreadable
  local n
  n=$(sed -n 's/^Rows checked against ground truth:[[:space:]]*\([0-9]\+\).*/\1/p;
              s/^cells compared across neumann\/linextrap:[[:space:]]*\([0-9]\+\).*/\1/p' \
        "$1" 2>/dev/null | head -1)
  case "$n" in ''|*[!0-9]*) printf -- '-1' ;; *) printf '%s' "$n" ;; esac
}
count_kind() {  # count_kind <check.log> <KIND> -> N (0 if the heading is absent)
  awk -v k="$2" '
    index($0, "=== " k) == 1 {
      line = $0
      sub(/ ===[[:space:]]*$/, "", line)
      if (match(line, /\([0-9]+\)$/)) { print substr(line, RSTART+1, RLENGTH-2); found=1; exit }
    }
    END { if (!found) print 0 }' "$1" 2>/dev/null
}
smooth_cross_of() {  # smooth_cross_of <check.log> -> cross-patch cell count
  local n
  n=$(sed -n 's/^RESULT: Channel 1 is LIVE\. The outer-BC choice changes \([0-9]\+\) cross-patch.*/\1/p' \
        "$1" 2>/dev/null | head -1)
  if [[ -z "$n" ]] && grep -q '^RESULT: Channel 1 is INERT' "$1" 2>/dev/null; then n=0; fi
  case "$n" in ''|*[!0-9]*) printf -- '-1' ;; *) printf '%s' "$n" ;; esac
}

# ---- derived par files ------------------------------------------------------
# A cell that is not (slave off, 1 rank) needs its own par file, because
# IO::out_dir = $parfile means the output directory IS the par-file basename --
# two cells sharing a par file would share, and overwrite, one output tree. The
# derived file is a copy plus AT MOST ONE functional line, regenerated on every
# invocation so it cannot drift from the original.
derive_par() {  # derive_par <id> <base-par> <slave> -> echoes the par path
  local id="$1" base="$2" slave="$3" src="$PAR_DIR/$2.par" dst="$GEN_PAR_DIR/$1.par"
  if [[ "$id" == "$base" ]]; then printf '%s' "$src"; return 0; fi
  { cat "$src"
    printf '\n# --- derived by run_checks.sh, do not edit -----------------------------\n'
    printf '# Cell "%s" of the battery: %s.par with slave_overlap = %s.\n' "$id" "$base" "$slave"
    printf '# It exists as a separate file only because IO::out_dir = $parfile, so the\n'
    printf '# output directory is the par-file name and two cells must not share one.\n'
    if [[ "$slave" == yes ]]; then
      printf 'CapyrX_MultiPatch::slave_overlap = yes\n'
    fi
  } > "$dst" || return 1
  printf '%s' "$dst"
}

# A cell carrying CarpetX::refine_grid_layout = no at more than one rank is the
# upstream Alltoallv bug's reproducer, not a cell of this battery. (The
# amrex_parameters form, amr.refine_grid_layout=0, has the same effect but is
# not matched here.)
forces_one_box() {  # forces_one_box <par-path> -> 0 if it disables refine_grid_layout
  grep -Eiq '^[[:space:]]*CarpetX::refine_grid_layout[[:space:]]*=[[:space:]]*"?(no|false|0)"?' "$1"
}

# ---- the runner -------------------------------------------------------------
run_cell() {  # run_cell <id> <par-path> <nranks> -> cactus rc (127 = never launched)
  local id="$1" par="$2" nr="$3"
  local out="$LOG_DIR/$id.run.out" err="$LOG_DIR/$id.run.err"
  if [[ "$SKIP_RUN" == "1" ]]; then
    # Do NOT touch <id>.run.{out,err}. They are the archived run's own streams
    # and the ONLY record of that run's box layout, which the summary reads back
    # out of them -- writing a "reusing existing" note over them destroys the
    # evidence the re-check exists to re-examine, and leaves the layout column
    # blank for every cell.
    [[ -f "$out" ]] || echo "run_checks.sh: SKIP_RUN=1 and no archived log for cell $id" >&2
    return 0
  fi
  rm -rf "${EXE_DIR:?}/$id"
  if [[ "$LAUNCHER" == none ]]; then
    [[ "$nr" == 1 ]] || { echo "MPIEXEC=none cannot run $nr ranks" >"$err"; : >"$out"; return 127; }
    ( cd "$EXE_DIR" && "$CACTUS_SIM" -L3 "$par" ) >"$out" 2>"$err"
  else
    ( cd "$EXE_DIR" && "$LAUNCHER" $MPI_ARGS -n "$nr" "$CACTUS_SIM" -L3 "$par" ) >"$out" 2>"$err"
  fi
}

# expect_check <check.log> <expect> <rc> -> "" if it matches, else the drift text
expect_check() {
  local log="$1" expect="$2" rc="$3" detail="" body want_rc field k want got
  want_rc=${expect%%:*}
  [[ "$rc" == "$want_rc" ]] || detail="exit $rc != recorded $want_rc"
  body=${expect#"$want_rc"}
  while [[ -n "$body" ]]; do
    body=${body#:}
    field=${body%%:*}
    body=${body#"$field"}
    local IFS=','
    for kv in $field; do
      k=${kv%%=*}; want=${kv#*=}
      if [[ "$k" == rows ]]; then got=$(rows_of "$log"); else got=$(count_kind "$log" "$k"); fi
      [[ "$got" == "$want" ]] || detail="$detail${detail:+; }$k=$got != recorded $want"
    done
  done
  printf '%s' "$detail"
}

echo "== run_checks.sh =="
echo "binary   : $CACTUS_SIM"
echo "exe dir  : $EXE_DIR"
echo "launcher : ${LAUNCHER:-<not resolved: SKIP_RUN=1>}${LAUNCHER:+  ($MPI_ARGS)}"
echo "ranks    : $RANKS      omp: $OMP_NUM_THREADS      SKIP_RUN=$SKIP_RUN"
echo "cells    : ${CELLS_FILTER:-all ${#MATRIX[@]}}"
echo "logs     : $LOG_DIR"
echo

declare -A SMOOTH_OK=()
declare -A SMOOTHCONV_OK=()
declare -A WAVECONV_OK=()
declare -A ABCONV_OK=()
declare -A AMRCONV_OK=()
declare -A BSSNCONV_OK=()
declare -A NORMCONV_OK=()

for cell in "${MATRIX[@]}"; do
  IFS='|' read -r id kind base slave nr expect <<<"$cell"
  n_planned=$((n_planned + 1))

  # -- the two ways a cell is deliberately excluded, both of them loud --------
  if [[ -n "$CELLS_FILTER" && " $CELLS_FILTER " != *" $id "* ]]; then
    n_dropped=$((n_dropped + 1)); DROPPED_IDS+=("$id")
    record "DROPPED" "$id" "$nr" "-" "-" "-" "not in CELLS=$CELLS_FILTER"; continue
  fi
  if [[ " $RANKS " != *" $nr "* ]]; then
    n_dropped=$((n_dropped + 1)); DROPPED_IDS+=("$id")
    record "DROPPED" "$id" "$nr" "-" "-" "-" "rank $nr not in RANKS=$RANKS"; continue
  fi

  if [[ ! -f "$PAR_DIR/$base.par" ]]; then
    record "CANNOT-RUN" "$id" "$nr" "-" "-" "-" "missing par file: $PAR_DIR/$base.par"; continue
  fi
  par=$(derive_par "$id" "$base" "$slave") || {
    record "CANNOT-RUN" "$id" "$nr" "-" "-" "-" "could not write the derived par under $GEN_PAR_DIR"; continue; }

  if [[ "$nr" != 1 ]] && forces_one_box "$par"; then
    n_refused=$((n_refused + 1))
    record "REFUSED" "$id" "$nr" "-" "-" "-" \
      "CarpetX::refine_grid_layout is disabled: one box per patch at $nr ranks is the upstream Alltoallv reproducer, not a cell of this battery"
    continue
  fi

  echo "-- $id  ($base.par, slave=$slave, $nr rank(s))"
  run_cell "$id" "$par" "$nr"; run_rc=$?
  boxes=$(boxes_of "$LOG_DIR/$id.run.out")
  if [[ "$run_rc" != 0 ]]; then
    # A CI job keeps only this script's output, not the run's own streams.
    for stream in out err; do
      echo "   exit $run_rc; last lines of $id.run.$stream:"
      tail -n 20 "$LOG_DIR/$id.run.$stream" | cut -c1-400 | sed 's/^/     | /'
    done
    record "CANNOT-RUN" "$id" "$nr" "$boxes" "$run_rc" "-" \
      "cactus exited $run_rc (see $LOG_DIR/$id.run.{out,err})"; continue
  fi
  n_ran=$((n_ran + 1))

  case "$kind" in
    color)  tsvs=( "$EXE_DIR/$id"/$COLOR_TSV_GLOB ) ;;
    owner)  tsvs=( "$EXE_DIR/$id"/$OWNER_TSV_GLOB ) ;;
    nan)    tsvs=( "$EXE_DIR/$id"/$NAN_TSV_GLOB ) ;;
    smoothleg) tsvs=( "$EXE_DIR/$id"/$SMOOTH_TSV_GLOB ) ;;
    smoothconvleg) tsvs=( "$EXE_DIR/$id"/$SMOOTHCONV_TSV_GLOB ) ;;
    waveconvleg) tsvs=( "$EXE_DIR/$id"/$WAVECONV_TSV_GLOB ) ;;
    abconvleg) tsvs=( "$EXE_DIR/$id"/$WAVECONV_TSV_GLOB ) ;;
    amrconvleg) tsvs=( "$EXE_DIR/$id"/$WAVECONV_TSV_GLOB ) ;;
    bssnconvleg) tsvs=( "$EXE_DIR/$id"/$BSSNCONV_TSV_GLOB ) ;;
    normconvleg) tsvs=( "$EXE_DIR/$id"/$NORMCONV_THORN_GLOB "$EXE_DIR/$id"/$NORMCONV_CARPETX_GLOB ) ;;
    amr)    tsvs=( "$EXE_DIR/$id"/$AMR_TSV_GLOB ) ;;
  esac
  if [[ ${#tsvs[@]} -eq 0 ]]; then
    record "CANNOT-RUN" "$id" "$nr" "$boxes" 0 "-" "the run produced no $kind TSV in $EXE_DIR/$id"
    continue
  fi

  if [[ "$kind" == smoothleg ]]; then
    SMOOTH_OK[$id]=1
    record "PASS" "$id" "$nr" "$boxes" 0 "-" "ran; judged as part of its triplet"
    continue
  fi
  if [[ "$kind" == smoothconvleg ]]; then
    SMOOTHCONV_OK[$id]=1
    record "PASS" "$id" "$nr" "$boxes" 0 "-" "ran; judged as part of its convergence series"
    continue
  fi
  if [[ "$kind" == waveconvleg ]]; then
    # out_tsv (3d) dumps every group at it0 and the final iteration; keep only the
    # final-iteration phi + its coords (what check_wave_conv.py reads) and drop the
    # rest, so the series glob is unambiguous and the battery's disk stays bounded.
    ( cd "$EXE_DIR/$id" 2>/dev/null &&
      last=$(ls capyrx_wavetoy-state.it*.p*.tsv 2>/dev/null |
             grep -oE 'it[0-9]+' | sort -u | tail -1) &&
      [[ -n "$last" ]] &&
      ls ./*.tsv 2>/dev/null |
        grep -vE "(capyrx_wavetoy-state|coordinatesx-vertex_coords)\.${last}\." |
        xargs -r rm -f )
    WAVECONV_OK[$id]=1
    record "PASS" "$id" "$nr" "$boxes" 0 "-" "ran; judged as part of its convergence series"
    continue
  fi
  if [[ "$kind" == abconvleg ]]; then
    # Same prune as waveconvleg: keep only the final-iteration state + coords that
    # check_ab.py reads (the Llama/Thornburg06 A/B legs share the WaveToy output).
    ( cd "$EXE_DIR/$id" 2>/dev/null &&
      last=$(ls capyrx_wavetoy-state.it*.p*.tsv 2>/dev/null |
             grep -oE 'it[0-9]+' | sort -u | tail -1) &&
      [[ -n "$last" ]] &&
      ls ./*.tsv 2>/dev/null |
        grep -vE "(capyrx_wavetoy-state|coordinatesx-vertex_coords)\.${last}\." |
        xargs -r rm -f )
    ABCONV_OK[$id]=1
    record "PASS" "$id" "$nr" "$boxes" 0 "-" "ran; judged as part of its A/B series"
    continue
  fi
  if [[ "$kind" == amrconvleg ]]; then
    # Same prune as waveconvleg: keep only the final-iteration state + coords that
    # check_amr_conv.py reads (the cube-AMR legs share the WaveToy output; the
    # level-1 cells stay in the kept state TSV and the checker drops them itself).
    ( cd "$EXE_DIR/$id" 2>/dev/null &&
      last=$(ls capyrx_wavetoy-state.it*.p*.tsv 2>/dev/null |
             grep -oE 'it[0-9]+' | sort -u | tail -1) &&
      [[ -n "$last" ]] &&
      ls ./*.tsv 2>/dev/null |
        grep -vE "(capyrx_wavetoy-state|coordinatesx-vertex_coords)\.${last}\." |
        xargs -r rm -f )
    AMRCONV_OK[$id]=1
    record "PASS" "$id" "$nr" "$boxes" 0 "-" "ran; judged as part of its convergence series"
    continue
  fi
  if [[ "$kind" == normconvleg ]]; then
    NORMCONV_OK[$id]=1
    record "PASS" "$id" "$nr" "$boxes" 0 "-" "ran; judged as part of its convergence series"
    continue
  fi
  if [[ "$kind" == bssnconvleg ]]; then
    # out_tsv dumps ham, mom and vertex_coords at it0 and the final iteration; keep
    # only the final-iteration ham + mom + coords (what check_bssn_conv.py reads) and
    # drop the rest, so the series glob is unambiguous and disk stays bounded.
    ( cd "$EXE_DIR/$id" 2>/dev/null &&
      last=$(ls canudax_bssnmol-ham.it*.p*.tsv 2>/dev/null |
             grep -oE 'it[0-9]+' | sort -u | tail -1) &&
      [[ -n "$last" ]] &&
      ls ./*.tsv 2>/dev/null |
        grep -vE "(canudax_bssnmol-ham|canudax_bssnmol-mom|coordinatesx-vertex_coords)\.${last}\." |
        xargs -r rm -f )
    BSSNCONV_OK[$id]=1
    record "PASS" "$id" "$nr" "$boxes" 0 "-" "ran; judged as part of its convergence series"
    continue
  fi

  clog="$LOG_DIR/$id.check.log"
  case "$kind" in
    color) python3 "$CHECK_COLOR" --max-examples 20 "${tsvs[@]}" >"$clog" 2>&1 ;;
    owner) python3 "$CHECK_COLOR" --owner --max-examples 20 "${tsvs[@]}" >"$clog" 2>&1 ;;
    nan)   python3 "$CHECK_NAN"   --max-examples 20 "${tsvs[@]}" >"$clog" 2>&1 ;;
    amr)   python3 "$CHECK_AMR"   --max-examples 20 "${tsvs[@]}" >"$clog" 2>&1 ;;
  esac
  rc=$?
  rows=$(rows_of "$clog")
  result_line="$(grep -m1 '^RESULT:' "$clog" | cut -c1-120 || true)"

  if [[ "$rc" -gt 2 ]]; then
    record "CANNOT-RUN" "$id" "$nr" "$boxes" "$rc" "$rows" "checker crashed (see $clog)"; continue
  fi
  if [[ "$rc" == 2 ]]; then
    record "CANNOT-RUN" "$id" "$nr" "$boxes" "$rc" "$rows" "${result_line:-checker could not run; see $clog}"; continue
  fi
  # check_nan_test.py has no could-not-run exit code at all, so an empty join
  # would read as a clean pass. Close that here, for every kind.
  if [[ "$rows" -le 0 ]]; then
    record "CANNOT-RUN" "$id" "$nr" "$boxes" "$rc" "$rows" \
      "the checker validated zero rows -- broken join or truncated output (see $clog)"; continue
  fi
  drift=$(expect_check "$clog" "$expect" "$rc")
  if [[ -n "$drift" ]]; then
    record "DRIFT" "$id" "$nr" "$boxes" "$rc" "$rows" "$drift -- ${result_line:-}"
  elif [[ "$rc" == 1 && "${expect%%:*}" != 1 ]]; then
    record "REGRESSION" "$id" "$nr" "$boxes" "$rc" "$rows" "${result_line:-incorrect interpatch data}"
  else
    record "PASS" "$id" "$nr" "$boxes" "$rc" "$rows" "${result_line:-}"
  fi
done

# ---- the smooth triplets ----------------------------------------------------
for t in "${SMOOTH_TRIPLETS[@]}"; do
  IFS='|' read -r field neu_id lin_id non_id want_rc want_cross <<<"$t"
  n_planned=$((n_planned + 1))
  missing=""
  for leg in "$neu_id" "$lin_id" "$non_id"; do
    [[ -n "${SMOOTH_OK[$leg]:-}" ]] || missing="$missing $leg"
  done
  if [[ -n "$missing" ]]; then
    # If every leg was dropped on purpose, the triplet is dropped too; if only
    # some are missing, the triplet could not run.
    if [[ -n "$CELLS_FILTER" && " $CELLS_FILTER " != *" $neu_id "* ]]; then
      n_dropped=$((n_dropped + 1)); DROPPED_IDS+=("${field}_triplet")
      record "DROPPED" "${field}_triplet" 1 "-" "-" "-" "legs not in CELLS="
    else
      record "CANNOT-RUN" "${field}_triplet" 1 "-" "-" "-" "leg(s) never produced output:$missing"
    fi
    continue
  fi
  echo "-- ${field}_triplet  (neumann / linextrap / none)"
  # --neumann/--linextrap/--none each take ONE path, and the smooth cells are
  # 1-rank only, so each glob below resolves to exactly one file. A multi-rank
  # smooth cell would need the checker to accept several TSVs per leg first.
  clog="$LOG_DIR/${field}_triplet.check.log"
  python3 "$CHECK_SMOOTH" --max-examples 20 \
    --neumann   "$EXE_DIR/$neu_id"/$SMOOTH_TSV_GLOB \
    --linextrap "$EXE_DIR/$lin_id"/$SMOOTH_TSV_GLOB \
    --none      "$EXE_DIR/$non_id"/$SMOOTH_TSV_GLOB >"$clog" 2>&1
  rc=$?
  rows=$(rows_of "$clog")
  cross=$(smooth_cross_of "$clog")
  result_line="$(grep -m1 '^RESULT:' "$clog" | cut -c1-120 || true)"
  n_ran=$((n_ran + 1))
  if [[ "$rc" -gt 2 || "$rc" == 2 ]]; then
    record "CANNOT-RUN" "${field}_triplet" 1 "-" "$rc" "$rows" \
      "${result_line:-interior invariant broken, or the checker could not run; see $clog}"
    continue
  fi
  # The guard that silently disables itself. A skipped guard means the A/B
  # premise was never verified, which is exactly the "could not run" case.
  if grep -q '^interior-invariant guard: SKIPPED' "$clog"; then
    record "CANNOT-RUN" "${field}_triplet" 1 "-" "$rc" "$rows" \
      "the checker's interior-invariant guard SKIPPED itself (cell counts unrecoverable); the A/B premise is unverified"
    continue
  fi
  if [[ "$rows" -le 0 ]]; then
    record "CANNOT-RUN" "${field}_triplet" 1 "-" "$rc" "$rows" "zero cells compared (see $clog)"
    continue
  fi
  detail=""
  [[ "$rc" == "$want_rc" ]] || detail="exit $rc != recorded $want_rc"
  [[ "$cross" == "$want_cross" ]] || detail="$detail${detail:+; }cross-patch=$cross != recorded $want_cross"
  if [[ -n "$detail" ]]; then
    record "DRIFT" "${field}_triplet" 1 "-" "$rc" "$rows" "$detail -- ${result_line:-}"
  else
    record "PASS" "${field}_triplet" 1 "-" "$rc" "$rows" "${result_line:-}"
  fi
done

# ---- the Llama smooth-field convergence series ------------------------------
for s in "${SMOOTH_CONV[@]}"; do
  IFS='|' read -r series n1 n2 n3 want_rc want_rows <<<"$s"
  n_planned=$((n_planned + 1))
  missing=""
  for leg in "$n1" "$n2" "$n3"; do
    [[ -n "${SMOOTHCONV_OK[$leg]:-}" ]] || missing="$missing $leg"
  done
  if [[ -n "$missing" ]]; then
    if [[ -n "$CELLS_FILTER" && " $CELLS_FILTER " != *" $n1 "* ]]; then
      n_dropped=$((n_dropped + 1)); DROPPED_IDS+=("${series}_conv")
      record "DROPPED" "${series}_conv" 1 "-" "-" "-" "legs not in CELLS="
    else
      record "CANNOT-RUN" "${series}_conv" 1 "-" "-" "-" "leg(s) never produced output:$missing"
    fi
    continue
  fi
  echo "-- ${series}_conv  (N=16/32/64 interpatch convergence)"
  clog="$LOG_DIR/${series}_conv.check.log"
  # Each leg writes exactly one test_data TSV at 1 rank, so each glob is one file.
  python3 "$CHECK_SMOOTH_CONV" --max-examples 20 \
    "$EXE_DIR/$n1"/$SMOOTHCONV_TSV_GLOB \
    "$EXE_DIR/$n2"/$SMOOTHCONV_TSV_GLOB \
    "$EXE_DIR/$n3"/$SMOOTHCONV_TSV_GLOB >"$clog" 2>&1
  rc=$?
  rows=$(rows_of "$clog")
  result_line="$(grep -m1 '^RESULT:' "$clog" | cut -c1-120 || true)"
  n_ran=$((n_ran + 1))
  if [[ "$rc" -gt 2 || "$rc" == 2 ]]; then
    record "CANNOT-RUN" "${series}_conv" 1 "-" "$rc" "$rows" \
      "${result_line:-checker could not run; see $clog}"
    continue
  fi
  if [[ "$rows" -le 0 ]]; then
    record "CANNOT-RUN" "${series}_conv" 1 "-" "$rc" "$rows" "zero rows checked (see $clog)"
    continue
  fi
  detail=""
  [[ "$rc" == "$want_rc" ]] || detail="exit $rc != recorded $want_rc"
  [[ "$rows" == "$want_rows" ]] || detail="$detail${detail:+; }rows=$rows != recorded $want_rows"
  if [[ -n "$detail" ]]; then
    record "DRIFT" "${series}_conv" 1 "-" "$rc" "$rows" "$detail -- ${result_line:-}"
  elif [[ "$rc" == 1 && "$want_rc" != 1 ]]; then
    record "REGRESSION" "${series}_conv" 1 "-" "$rc" "$rows" "${result_line:-order below floor or donor dropped}"
  else
    record "PASS" "${series}_conv" 1 "-" "$rc" "$rows" "${result_line:-}"
  fi
done

# ---- the Llama WaveToy evolution convergence series -------------------------
for s in "${WAVE_CONV[@]}"; do
  IFS='|' read -r series n1 n2 n3 want_rc want_rows <<<"$s"
  n_planned=$((n_planned + 1))
  missing=""
  for leg in "$n1" "$n2" "$n3"; do
    [[ -n "${WAVECONV_OK[$leg]:-}" ]] || missing="$missing $leg"
  done
  if [[ -n "$missing" ]]; then
    if [[ -n "$CELLS_FILTER" && " $CELLS_FILTER " != *" $n1 "* ]]; then
      n_dropped=$((n_dropped + 1)); DROPPED_IDS+=("${series}_conv")
      record "DROPPED" "${series}_conv" 1 "-" "-" "-" "legs not in CELLS="
    else
      record "CANNOT-RUN" "${series}_conv" 1 "-" "-" "-" "leg(s) never produced output:$missing"
    fi
    continue
  fi
  echo "-- ${series}_conv  (N=16/32/64 evolution self-convergence)"
  clog="$LOG_DIR/${series}_conv.check.log"
  # Each leg is pruned to one final-iteration state TSV at 1 rank, so each glob is
  # one file.
  python3 "$CHECK_WAVE_CONV" \
    "$EXE_DIR/$n1"/$WAVECONV_TSV_GLOB \
    "$EXE_DIR/$n2"/$WAVECONV_TSV_GLOB \
    "$EXE_DIR/$n3"/$WAVECONV_TSV_GLOB >"$clog" 2>&1
  rc=$?
  rows=$(rows_of "$clog")
  result_line="$(grep -m1 '^RESULT:' "$clog" | cut -c1-120 || true)"
  n_ran=$((n_ran + 1))
  if [[ "$rc" -gt 2 || "$rc" == 2 ]]; then
    record "CANNOT-RUN" "${series}_conv" 1 "-" "$rc" "$rows" \
      "${result_line:-checker could not run; see $clog}"
    continue
  fi
  if [[ "$rows" -le 0 ]]; then
    record "CANNOT-RUN" "${series}_conv" 1 "-" "$rc" "$rows" "zero rows checked (see $clog)"
    continue
  fi
  detail=""
  [[ "$rc" == "$want_rc" ]] || detail="exit $rc != recorded $want_rc"
  [[ "$want_rows" == - || "$rows" == "$want_rows" ]] || detail="$detail${detail:+; }rows=$rows != recorded $want_rows"
  if [[ -n "$detail" ]]; then
    record "DRIFT" "${series}_conv" 1 "-" "$rc" "$rows" "$detail -- ${result_line:-}"
  elif [[ "$rc" == 1 && "$want_rc" != 1 ]]; then
    record "REGRESSION" "${series}_conv" 1 "-" "$rc" "$rows" "${result_line:-order below floor or seam ratio unbounded}"
  else
    record "PASS" "${series}_conv" 1 "-" "$rc" "$rows" "${result_line:-}"
  fi
done

# ---- the Llama vs Thornburg06 A/B series ------------------------------------
for s in "${AB_CONV[@]}"; do
  IFS='|' read -r series l1 l2 l3 t1 t2 t3 want_rc want_rows <<<"$s"
  n_planned=$((n_planned + 1))
  missing=""
  for leg in "$l1" "$l2" "$l3" "$t1" "$t2" "$t3"; do
    [[ -n "${ABCONV_OK[$leg]:-}" ]] || missing="$missing $leg"
  done
  if [[ -n "$missing" ]]; then
    if [[ -n "$CELLS_FILTER" && " $CELLS_FILTER " != *" $l1 "* ]]; then
      n_dropped=$((n_dropped + 1)); DROPPED_IDS+=("${series}_ab")
      record "DROPPED" "${series}_ab" 1 "-" "-" "-" "legs not in CELLS="
    else
      record "CANNOT-RUN" "${series}_ab" 1 "-" "-" "-" "leg(s) never produced output:$missing"
    fi
    continue
  fi
  echo "-- ${series}_ab  (Llama vs Thornburg06, isolate cube coupling)"
  clog="$LOG_DIR/${series}_ab.check.log"
  python3 "$CHECK_AB" \
    "$EXE_DIR/$l1"/$WAVECONV_TSV_GLOB "$EXE_DIR/$l2"/$WAVECONV_TSV_GLOB \
    "$EXE_DIR/$l3"/$WAVECONV_TSV_GLOB "$EXE_DIR/$t1"/$WAVECONV_TSV_GLOB \
    "$EXE_DIR/$t2"/$WAVECONV_TSV_GLOB "$EXE_DIR/$t3"/$WAVECONV_TSV_GLOB >"$clog" 2>&1
  rc=$?
  rows=$(rows_of "$clog")
  result_line="$(grep -m1 '^RESULT:' "$clog" | cut -c1-120 || true)"
  n_ran=$((n_ran + 1))
  if [[ "$rc" -gt 2 || "$rc" == 2 ]]; then
    record "CANNOT-RUN" "${series}_ab" 1 "-" "$rc" "$rows" \
      "${result_line:-checker could not run; see $clog}"
    continue
  fi
  if [[ "$rows" -le 0 ]]; then
    record "CANNOT-RUN" "${series}_ab" 1 "-" "$rc" "$rows" "zero rows checked (see $clog)"
    continue
  fi
  detail=""
  [[ "$rc" == "$want_rc" ]] || detail="exit $rc != recorded $want_rc"
  [[ "$want_rows" == - || "$rows" == "$want_rows" ]] || detail="$detail${detail:+; }rows=$rows != recorded $want_rows"
  if [[ -n "$detail" ]]; then
    record "DRIFT" "${series}_ab" 1 "-" "$rc" "$rows" "$detail -- ${result_line:-}"
  elif [[ "$rc" == 1 && "$want_rc" != 1 ]]; then
    record "REGRESSION" "${series}_ab" 1 "-" "$rc" "$rows" "${result_line:-outer band not isolated or coupling not exercised}"
  else
    record "PASS" "${series}_ab" 1 "-" "$rc" "$rows" "${result_line:-}"
  fi
done

# ---- the Llama cube-AMR convergence series ----------------------------------
for s in "${AMR_CONV[@]}"; do
  IFS='|' read -r series a1 a2 u1 u2 want_rc want_rows <<<"$s"
  n_planned=$((n_planned + 1))
  missing=""
  for leg in "$a1" "$a2" "$u1" "$u2"; do
    [[ -n "${AMRCONV_OK[$leg]:-}" ]] || missing="$missing $leg"
  done
  if [[ -n "$missing" ]]; then
    if [[ -n "$CELLS_FILTER" && " $CELLS_FILTER " != *" $a1 "* ]]; then
      n_dropped=$((n_dropped + 1)); DROPPED_IDS+=("${series}_amrconv")
      record "DROPPED" "${series}_amrconv" 1 "-" "-" "-" "legs not in CELLS="
    else
      record "CANNOT-RUN" "${series}_amrconv" 1 "-" "-" "-" "leg(s) never produced output:$missing"
    fi
    continue
  fi
  echo "-- ${series}_amrconv  (cube-AMR vs unigrid, N=32/64, order across both boundaries)"
  clog="$LOG_DIR/${series}_amrconv.check.log"
  python3 "$CHECK_AMR_CONV" \
    "$EXE_DIR/$a1"/$WAVECONV_TSV_GLOB "$EXE_DIR/$a2"/$WAVECONV_TSV_GLOB \
    "$EXE_DIR/$u1"/$WAVECONV_TSV_GLOB "$EXE_DIR/$u2"/$WAVECONV_TSV_GLOB >"$clog" 2>&1
  rc=$?
  rows=$(rows_of "$clog")
  result_line="$(grep -m1 '^RESULT:' "$clog" | cut -c1-120 || true)"
  n_ran=$((n_ran + 1))
  if [[ "$rc" -gt 2 || "$rc" == 2 ]]; then
    record "CANNOT-RUN" "${series}_amrconv" 1 "-" "$rc" "$rows" \
      "${result_line:-checker could not run; see $clog}"
    continue
  fi
  if [[ "$rows" -le 0 ]]; then
    record "CANNOT-RUN" "${series}_amrconv" 1 "-" "$rc" "$rows" "zero rows checked (see $clog)"
    continue
  fi
  detail=""
  [[ "$rc" == "$want_rc" ]] || detail="exit $rc != recorded $want_rc"
  [[ "$want_rows" == - || "$rows" == "$want_rows" ]] || detail="$detail${detail:+; }rows=$rows != recorded $want_rows"
  if [[ -n "$detail" ]]; then
    record "DRIFT" "${series}_amrconv" 1 "-" "$rc" "$rows" "$detail -- ${result_line:-}"
  elif [[ "$rc" == 1 && "$want_rc" != 1 ]]; then
    record "REGRESSION" "${series}_amrconv" 1 "-" "$rc" "$rows" "${result_line:-order below floor across a boundary}"
  else
    record "PASS" "${series}_amrconv" 1 "-" "$rc" "$rows" "${result_line:-}"
  fi
done

# ---- the Llama BSSN gauge-wave constraint convergence series ----------------
for s in "${BSSN_CONV[@]}"; do
  IFS='|' read -r series n1 n2 n3 want_rc want_rows <<<"$s"
  n_planned=$((n_planned + 1))
  legs=( "$n1" "$n2" )
  [[ "$n3" == - ]] || legs+=( "$n3" )
  missing=""; unselected=""
  for leg in "${legs[@]}"; do
    [[ -n "${BSSNCONV_OK[$leg]:-}" ]] || missing="$missing $leg"
    [[ -z "$CELLS_FILTER" || " $CELLS_FILTER " == *" $leg "* ]] || unselected=1
  done
  if [[ -n "$missing" ]]; then
    if [[ -n "$unselected" ]]; then
      n_dropped=$((n_dropped + 1)); DROPPED_IDS+=("${series}_bssnconv")
      record "DROPPED" "${series}_bssnconv" 1 "-" "-" "-" "legs not in CELLS="
    else
      record "CANNOT-RUN" "${series}_bssnconv" 1 "-" "-" "-" "leg(s) never produced output:$missing"
    fi
    continue
  fi
  echo "-- ${series}_bssnconv  (${legs[*]}: gauge-wave constraint convergence)"
  clog="$LOG_DIR/${series}_bssnconv.check.log"
  # Each leg is pruned to one final-iteration ham TSV at 1 rank, so each glob is one
  # file; the checker derives the mom + coords companions by name.
  hams=()
  for leg in "${legs[@]}"; do hams+=( "$EXE_DIR/$leg"/$BSSNCONV_TSV_GLOB ); done
  python3 "$CHECK_BSSN_CONV" "${hams[@]}" >"$clog" 2>&1
  rc=$?
  rows=$(rows_of "$clog")
  result_line="$(grep -m1 '^RESULT:' "$clog" | cut -c1-120 || true)"
  n_ran=$((n_ran + 1))
  if [[ "$rc" -gt 2 || "$rc" == 2 ]]; then
    record "CANNOT-RUN" "${series}_bssnconv" 1 "-" "$rc" "$rows" \
      "${result_line:-checker could not run; see $clog}"
    continue
  fi
  if [[ "$rows" -le 0 ]]; then
    record "CANNOT-RUN" "${series}_bssnconv" 1 "-" "$rc" "$rows" "zero rows checked (see $clog)"
    continue
  fi
  detail=""
  [[ "$rc" == "$want_rc" ]] || detail="exit $rc != recorded $want_rc"
  [[ "$want_rows" == - || "$rows" == "$want_rows" ]] || detail="$detail${detail:+; }rows=$rows != recorded $want_rows"
  if [[ -n "$detail" ]]; then
    record "DRIFT" "${series}_bssnconv" 1 "-" "$rc" "$rows" "$detail -- ${result_line:-}"
  elif [[ "$rc" == 1 && "$want_rc" != 1 ]]; then
    record "REGRESSION" "${series}_bssnconv" 1 "-" "$rc" "$rows" "${result_line:-order below floor or seam ratio unbounded}"
  else
    record "PASS" "${series}_bssnconv" 1 "-" "$rc" "$rows" "${result_line:-}"
  fi
done

# ---- the norm convergence series --------------------------------------------
for s in "${NORM_CONV[@]}"; do
  IFS='|' read -r series leglist checkargs want_rc want_rows <<<"$s"
  n_planned=$((n_planned + 1))
  IFS=',' read -r -a legs <<<"$leglist"
  missing=""; unselected=""
  for leg in "${legs[@]}"; do
    [[ -n "${NORMCONV_OK[$leg]:-}" ]] || missing="$missing $leg"
    [[ -z "$CELLS_FILTER" || " $CELLS_FILTER " == *" $leg "* ]] || unselected=1
  done
  if [[ -n "$missing" ]]; then
    if [[ -n "$unselected" ]]; then
      n_dropped=$((n_dropped + 1)); DROPPED_IDS+=("${series}_conv")
      record "DROPPED" "${series}_conv" 1 "-" "-" "-" "legs not in CELLS="
    else
      record "CANNOT-RUN" "${series}_conv" 1 "-" "-" "-" "leg(s) never produced output:$missing"
    fi
    continue
  fi
  echo "-- ${series}_conv  (${legs[*]})"
  clog="$LOG_DIR/${series}_conv.check.log"
  dirs=()
  for leg in "${legs[@]}"; do dirs+=( "$EXE_DIR/$leg" ); done
  # The arguments hold no spaces or globs, so word splitting is what is wanted.
  # shellcheck disable=SC2086
  python3 "$CHECK_NORM_CONV" --label "$series" ${checkargs//PAR_DIR/$PAR_DIR} \
    "${dirs[@]}" >"$clog" 2>&1
  rc=$?
  rows=$(rows_of "$clog")
  result_line="$(grep -m1 '^RESULT:' "$clog" | cut -c1-120 || true)"
  n_ran=$((n_ran + 1))
  if [[ "$rc" -gt 2 || "$rc" == 2 ]]; then
    record "CANNOT-RUN" "${series}_conv" 1 "-" "$rc" "$rows" \
      "${result_line:-checker could not run; see $clog}"
    continue
  fi
  if [[ "$rows" -le 0 ]]; then
    record "CANNOT-RUN" "${series}_conv" 1 "-" "$rc" "$rows" "zero rows checked (see $clog)"
    continue
  fi
  detail=""
  [[ "$rc" == "$want_rc" ]] || detail="exit $rc != recorded $want_rc"
  [[ "$rows" == "$want_rows" ]] || detail="$detail${detail:+; }rows=$rows != recorded $want_rows"
  if [[ "$rc" == 1 && "$want_rc" != 1 ]]; then
    record "REGRESSION" "${series}_conv" 1 "-" "$rc" "$rows" "${result_line:-order below floor}${detail:+ -- $detail}"
  elif [[ -n "$detail" ]]; then
    record "DRIFT" "${series}_conv" 1 "-" "$rc" "$rows" "$detail -- ${result_line:-}"
  else
    record "PASS" "${series}_conv" 1 "-" "$rc" "$rows" "${result_line:-}"
  fi
done

# ---- summary ----------------------------------------------------------------
echo
echo "== summary =="
printf '  %-11s %-30s %-2s %-9s %-4s %-9s %s\n' STATUS CELL NR BOXES RC ROWS DETAIL
for line in "${SUMMARY[@]}"; do echo "  $line"; done
echo
echo "  BOXES is read from each run's own log ('level L: N boxes'), as lN:<boxes>x<patches>."
echo "  ROWS is the checker's own 'rows checked against ground truth'."
echo
printf 'COVERAGE: %d cells planned, %d ran, %d dropped, %d refused.\n' \
  "$n_planned" "$n_ran" "$n_dropped" "$n_refused"
[[ "$n_dropped" == 0 ]] || printf 'DROPPED : %s\n' "${DROPPED_IDS[*]}"

if [[ "$n_ran" == 0 ]]; then
  echo "OVERALL: FAIL -- nothing ran. A battery that covered no cell is not a result."
  exit 2
elif [[ "$had_regression" == "1" ]]; then
  echo "OVERALL: FAIL -- a cell regressed, or a pinned number drifted."
  exit 1
elif [[ "$had_cantrun" == "1" ]]; then
  echo "OVERALL: FAIL -- a cell could not run or was refused; the coverage above is not what it claims."
  exit 2
else
  echo "OVERALL: PASS -- every cell that ran matched its recorded state."
  exit 0
fi
