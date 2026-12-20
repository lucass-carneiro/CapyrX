#include "multipatch.hxx"

#include "patch_systems.hxx"
#include "type_aliases.hxx"

#include "cartesian/cartesian.hxx"
#include "cubed_sphere/cubed_sphere.hxx"
#include "llama/llama.hxx"
#include "thornburg06/thornburg06.hxx"
#include "two_cubes/two_cubes.hxx"

#include "../../../CarpetX/CarpetX/src/timer.hxx"

#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop_device.hxx>

#ifdef __CUDACC__
#include <nvtx3/nvToolsExt.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>

namespace CapyrX::MultiPatch {

std::unique_ptr<PatchSystem> g_patch_system{nullptr};

extern "C" CCTK_INT
MultiPatch1_GetSystemSpecification(CCTK_INT *restrict const npatches) {
  *npatches = g_patch_system->patches.size();
  return 0;
}

extern "C" CCTK_INT MultiPatch1_PatchIsCartesian(const CCTK_INT ipatch) {
  assert(ipatch >= 0 && ipatch < g_patch_system->patches.size());
  const auto &patch{g_patch_system->patches.at(ipatch)};
  return static_cast<CCTK_INT>(patch.is_cartesian);
}

extern "C" CCTK_INT MultiPatch1_cIsRadial(const CCTK_INT ipatch) {
  assert(ipatch >= 0 && ipatch < g_patch_system->patches.size());
  const auto &patch{g_patch_system->patches.at(ipatch)};
  return static_cast<CCTK_INT>(patch.c_is_radial);
}

extern "C" CCTK_INT MultiPatch1_GetPatchSpecification(
    const CCTK_INT ipatch, CCTK_INT *restrict const is_cartesian,
    const CCTK_INT size, CCTK_INT *restrict const ncells,
    CCTK_REAL *restrict const xmin, CCTK_REAL *restrict const xmax) {

  assert(ipatch >= 0 && ipatch < g_patch_system->patches.size());
  assert(size == dim);

  const auto &patch{g_patch_system->patches.at(ipatch)};

  if (is_cartesian != nullptr) {
    *is_cartesian = static_cast<CCTK_INT>(patch.is_cartesian);
  }

  if (ncells != nullptr && xmin != nullptr && xmax != nullptr) {
    for (int d = 0; d < dim; ++d) {
      ncells[d] = patch.ncells[d];
      xmin[d] = patch.xmin[d];
      xmax[d] = patch.xmax[d];
    }
  }

  return 0;
}

extern "C" CCTK_INT MultiPatch1_GetBoundarySpecification2(
    const CCTK_INT ipatch, const CCTK_INT size,
    CCTK_INT *restrict const is_interpatch_boundary) {

  assert(ipatch >= 0 && ipatch < g_patch_system->patches.size());
  assert(size == 2 * dim);

  const auto &patch{g_patch_system->patches.at(ipatch)};

  for (int f = 0; f < 2; ++f) {
    for (int d = 0; d < dim; ++d) {
      is_interpatch_boundary[2 * d + f] = !patch.faces[f][d].is_outer_boundary;
    }
  }

  return 0;
}

template <CapyrX::MultiPatch::PatchSystems sys>
static inline void global2local_kernel(const CCTK_INT npoints,
                                       const CCTK_REAL *restrict const globalsx,
                                       const CCTK_REAL *restrict const globalsy,
                                       const CCTK_REAL *restrict const globalsz,
                                       CCTK_INT *restrict const patches,
                                       CCTK_REAL *restrict const localsx,
                                       CCTK_REAL *restrict const localsy,
                                       CCTK_REAL *restrict const localsz) {

  using namespace CapyrX::MultiPatch;

  DECLARE_CCTK_PARAMETERS;

  for (int n = 0; n < npoints; ++n) {
    const svec_t global_coords{globalsx[n], globalsy[n], globalsz[n]};

    std_tuple<int, svec_t> g2l{};

    if constexpr (sys == PatchSystems::cartesian) {
      const Cartesian::PatchParams p{
          .ncells_i = cartesian_ncells_i,
          .ncells_j = cartesian_ncells_j,
          .ncells_k = cartesian_ncells_k,

          .xmin = cartesian_xmin,
          .ymin = cartesian_ymin,
          .zmin = cartesian_zmin,

          .xmax = cartesian_xmax,
          .ymax = cartesian_ymax,
          .zmax = cartesian_zmax,
      };
      g2l = Cartesian::global2local(p, global_coords);
    } else if constexpr (sys == PatchSystems::cubed_spehre) {
      const CubedSphere::PatchParams p{.angular_cells = angular_cells,
                                       .radial_cells = radial_cells,
                                       .inner_boundary = inner_boundary_radius,
                                       .outer_boundary = outer_boundary_radius,
                                       .patch_overlap = patch_overlap};
      g2l = CubedSphere::global2local(p, global_coords);
    } else if constexpr (sys == PatchSystems::thornburg06) {
      const Thornburg06::PatchParams p{.angular_cells = angular_cells,
                                       .radial_cells = radial_cells,
                                       .inner_boundary = inner_boundary_radius,
                                       .outer_boundary = outer_boundary_radius,
                                       .patch_overlap = patch_overlap};
      g2l = Thornburg06::global2local(p, global_coords);
    } else if constexpr (sys == PatchSystems::two_cubes) {
      const TwoCubes::PatchParams p{.ncells_x = cartesian_ncells_i,
                                    .ncells_y = cartesian_ncells_j,
                                    .ncells_z = cartesian_ncells_k,

                                    .xmin = cartesian_xmin,
                                    .ymin = cartesian_ymin,
                                    .zmin = cartesian_zmin,

                                    .xmax = cartesian_xmax,
                                    .ymax = cartesian_ymax,
                                    .zmax = cartesian_zmax,

                                    .bend = two_cubes_bend,

                                    .patch_overlap = patch_overlap};
      g2l = TwoCubes::global2local(p, global_coords);
    } else if constexpr (sys == PatchSystems::llama) {
      const Llama::PatchParams p{.angular_cells = angular_cells,
                                 .radial_cells = radial_cells,
                                 .cube_ncells_i = cartesian_ncells_i,
                                 .cube_ncells_j = cartesian_ncells_j,
                                 .cube_ncells_k = cartesian_ncells_k,
                                 .inner_boundary = inner_boundary_radius,
                                 .outer_boundary = outer_boundary_radius,
                                 .patch_overlap = patch_overlap};
      g2l = Llama::global2local(p, global_coords);
    }

    const auto patch{std::get<0>(g2l)};
    const auto local_coords{std::get<1>(g2l)};
    patches[n] = patch;
    localsx[n] = local_coords(0);
    localsy[n] = local_coords(1);
    localsz[n] = local_coords(2);
  }
}

extern "C" void MultiPatch1_GlobalToLocal2(
    const CCTK_INT npoints, const CCTK_REAL *restrict const globalsx,
    const CCTK_REAL *restrict const globalsy,
    const CCTK_REAL *restrict const globalsz, CCTK_INT *restrict const patches,
    CCTK_REAL *restrict const localsx, CCTK_REAL *restrict const localsy,
    CCTK_REAL *restrict const localsz) {

#ifdef __CUDACC__
  const nvtxRangeId_t range =
      nvtxRangeStartA("CapyrX::MultiPatch1_GlobalToLocal2");
#endif

  static CarpetX::Timer timer("CapyrX::MultiPatch1_GlobalToLocal2");
  CarpetX::Interval interval(timer);

  DECLARE_CCTK_PARAMETERS;

  switch (g_patch_system->id_tag) {

  case PatchSystems::none:
    if (verbose) {
      CCTK_VWARN(CCTK_WARN_ALERT,
                 "MultiPatch1_GlobalToLocal2 called with no active patch "
                 "system. This should not have happened");
    }
    break;

  case PatchSystems::cartesian: {
    global2local_kernel<PatchSystems::cartesian>(npoints, globalsx, globalsy,
                                                 globalsz, patches, localsx,
                                                 localsy, localsz);
    break;
  }

  case PatchSystems::cubed_spehre: {
    global2local_kernel<PatchSystems::cubed_spehre>(npoints, globalsx, globalsy,
                                                    globalsz, patches, localsx,
                                                    localsy, localsz);
    break;
  }

  case PatchSystems::thornburg06: {
    global2local_kernel<PatchSystems::thornburg06>(npoints, globalsx, globalsy,
                                                   globalsz, patches, localsx,
                                                   localsy, localsz);
    break;
  }

  case PatchSystems::two_cubes: {
    global2local_kernel<PatchSystems::two_cubes>(npoints, globalsx, globalsy,
                                                 globalsz, patches, localsx,
                                                 localsy, localsz);
    break;
  }

  case PatchSystems::llama: {
    global2local_kernel<PatchSystems::llama>(npoints, globalsx, globalsy,
                                             globalsz, patches, localsx,
                                             localsy, localsz);
    break;
  }

  default:
    CCTK_VERROR(
        "MultiPatch1_GlobalToLocal2 called for an unknown patch system");
    break;
  }

#ifdef __CUDACC__
  nvtxRangeEnd(range);
#endif
}

template <CapyrX::MultiPatch::PatchSystems sys>
static inline void local2global_kernel(const CCTK_INT npoints,
                                       const CCTK_INT *restrict const patches,
                                       const CCTK_REAL *restrict const localsx,
                                       const CCTK_REAL *restrict const localsy,
                                       const CCTK_REAL *restrict const localsz,
                                       CCTK_REAL *restrict const globalsx,
                                       CCTK_REAL *restrict const globalsy,
                                       CCTK_REAL *restrict const globalsz) {
  using namespace CapyrX::MultiPatch;

  DECLARE_CCTK_PARAMETERS;

  for (CCTK_INT i = 0; i < npoints; i++) {
    const auto patch{patches[i]};
    const svec_t local_coords{localsx[i], localsy[i], localsz[i]};

    svec_t global_vars{};

    if constexpr (sys == PatchSystems::cartesian) {
      const Cartesian::PatchParams p{
          .ncells_i = cartesian_ncells_i,
          .ncells_j = cartesian_ncells_j,
          .ncells_k = cartesian_ncells_k,

          .xmin = cartesian_xmin,
          .ymin = cartesian_ymin,
          .zmin = cartesian_zmin,

          .xmax = cartesian_xmax,
          .ymax = cartesian_ymax,
          .zmax = cartesian_zmax,
      };
      global_vars = Cartesian::local2global(p, patch, local_coords);
    } else if constexpr (sys == PatchSystems::cubed_spehre) {
      const CubedSphere::PatchParams p{.angular_cells = angular_cells,
                                       .radial_cells = radial_cells,
                                       .inner_boundary = inner_boundary_radius,
                                       .outer_boundary = outer_boundary_radius,
                                       .patch_overlap = patch_overlap};
      global_vars = CubedSphere::local2global(p, patch, local_coords);
    } else if constexpr (sys == PatchSystems::thornburg06) {
      const Thornburg06::PatchParams p{.angular_cells = angular_cells,
                                       .radial_cells = radial_cells,
                                       .inner_boundary = inner_boundary_radius,
                                       .outer_boundary = outer_boundary_radius,
                                       .patch_overlap = patch_overlap};
      global_vars = Thornburg06::local2global(p, patch, local_coords);
    } else if constexpr (sys == PatchSystems::two_cubes) {
      const TwoCubes::PatchParams p{.ncells_x = cartesian_ncells_i,
                                    .ncells_y = cartesian_ncells_j,
                                    .ncells_z = cartesian_ncells_k,

                                    .xmin = cartesian_xmin,
                                    .ymin = cartesian_ymin,
                                    .zmin = cartesian_zmin,

                                    .xmax = cartesian_xmax,
                                    .ymax = cartesian_ymax,
                                    .zmax = cartesian_zmax,

                                    .bend = two_cubes_bend,

                                    .patch_overlap = patch_overlap};
      global_vars = TwoCubes::local2global(p, patch, local_coords);
    } else if constexpr (sys == PatchSystems::llama) {
      const Llama::PatchParams p{.angular_cells = angular_cells,
                                 .radial_cells = radial_cells,
                                 .cube_ncells_i = cartesian_ncells_i,
                                 .cube_ncells_j = cartesian_ncells_j,
                                 .cube_ncells_k = cartesian_ncells_k,
                                 .inner_boundary = inner_boundary_radius,
                                 .outer_boundary = outer_boundary_radius,
                                 .patch_overlap = patch_overlap};
      global_vars = Llama::local2global(p, patch, local_coords);
    }

    globalsx[i] = global_vars(0);
    globalsy[i] = global_vars(1);
    globalsz[i] = global_vars(2);
  }
}

extern "C" void MultiPatch1_LocalToGlobal2(
    const CCTK_INT npoints, const CCTK_INT *restrict const patches,
    const CCTK_REAL *restrict const localsx,
    const CCTK_REAL *restrict const localsy,
    const CCTK_REAL *restrict const localsz, CCTK_REAL *restrict const globalsx,
    CCTK_REAL *restrict const globalsy, CCTK_REAL *restrict const globalsz) {

#ifdef __CUDACC__
  const nvtxRangeId_t range =
      nvtxRangeStartA("CapyrX::MultiPatch1_LocalToGlobal2");
#endif

  static CarpetX::Timer timer("CapyrX::MultiPatch1_LocalToGlobal2");
  CarpetX::Interval interval(timer);

  DECLARE_CCTK_PARAMETERS;

  switch (g_patch_system->id_tag) {

  case PatchSystems::none:
    if (verbose) {
      CCTK_VWARN(CCTK_WARN_ALERT,
                 "MultiPatch1_LocalToGlobal2 called with no active patch "
                 "system. This should not have happened.");
    }
    break;

  case PatchSystems::cartesian: {
    local2global_kernel<PatchSystems::cartesian>(npoints, patches, localsx,
                                                 localsy, localsz, globalsx,
                                                 globalsy, globalsz);
    break;
  }

  case PatchSystems::cubed_spehre: {
    local2global_kernel<PatchSystems::cubed_spehre>(npoints, patches, localsx,
                                                    localsy, localsz, globalsx,
                                                    globalsy, globalsz);
    break;
  }

  case PatchSystems::thornburg06: {
    local2global_kernel<PatchSystems::thornburg06>(npoints, patches, localsx,
                                                   localsy, localsz, globalsx,
                                                   globalsy, globalsz);
    break;
  }

  case PatchSystems::two_cubes: {
    local2global_kernel<PatchSystems::two_cubes>(npoints, patches, localsx,
                                                 localsy, localsz, globalsx,
                                                 globalsy, globalsz);
    break;
  }

  case PatchSystems::llama: {
    local2global_kernel<PatchSystems::llama>(npoints, patches, localsx, localsy,
                                             localsz, globalsx, globalsy,
                                             globalsz);
    break;
  }

  default:
    CCTK_VERROR(
        "MultiPatch1_LocalToGlobal2 called for an unknown patch system");
    break;
  }

#ifdef __CUDACC__
  nvtxRangeEnd(range);
#endif
}

extern "C" int CapyrX_MultiPatch_Setup() {
#ifdef __CUDACC__
  const nvtxRangeId_t range =
      nvtxRangeStartA("CapyrX::CapyrX_MultiPatch_Setup");
#endif

  static CarpetX::Timer timer("CapyrX::CapyrX_MultiPatch_Setup");
  CarpetX::Interval interval(timer);

  DECLARE_CCTK_PARAMETERS;

  if (CCTK_EQUALS(patch_system, "none")) {
    g_patch_system = nullptr;

  } else if (CCTK_EQUALS(patch_system, "Cartesian")) {
    Cartesian::PatchParams p{
        .ncells_i = cartesian_ncells_i,
        .ncells_j = cartesian_ncells_j,
        .ncells_k = cartesian_ncells_k,

        .xmin = cartesian_xmin,
        .ymin = cartesian_ymin,
        .zmin = cartesian_zmin,

        .xmax = cartesian_xmax,
        .ymax = cartesian_ymax,
        .zmax = cartesian_zmax,
    };

    g_patch_system = std::make_unique<PatchSystem>(Cartesian::make_system(p));

  } else if (CCTK_EQUALS(patch_system, "Cubed sphere")) {
    CubedSphere::PatchParams p{.angular_cells = angular_cells,
                               .radial_cells = radial_cells,
                               .inner_boundary = inner_boundary_radius,
                               .outer_boundary = outer_boundary_radius,
                               .patch_overlap = patch_overlap};

    g_patch_system = std::make_unique<PatchSystem>(CubedSphere::make_system(p));

  } else if (CCTK_EQUALS(patch_system, "Thornburg06")) {
    const Thornburg06::PatchParams p{.angular_cells = angular_cells,
                                     .radial_cells = radial_cells,
                                     .inner_boundary = inner_boundary_radius,
                                     .outer_boundary = outer_boundary_radius,
                                     .patch_overlap = patch_overlap};

    g_patch_system = std::make_unique<PatchSystem>(Thornburg06::make_system(p));

  } else if (CCTK_EQUALS(patch_system, "TwoCubes")) {
    const TwoCubes::PatchParams p{.ncells_x = cartesian_ncells_i,
                                  .ncells_y = cartesian_ncells_j,
                                  .ncells_z = cartesian_ncells_k,

                                  .xmin = cartesian_xmin,
                                  .ymin = cartesian_ymin,
                                  .zmin = cartesian_zmin,

                                  .xmax = cartesian_xmax,
                                  .ymax = cartesian_ymax,
                                  .zmax = cartesian_zmax,

                                  .bend = two_cubes_bend,

                                  .patch_overlap = patch_overlap};

    g_patch_system = std::make_unique<PatchSystem>(TwoCubes::make_system(p));

  } else if (CCTK_EQUALS(patch_system, "Llama")) {
    const Llama::PatchParams p{.angular_cells = angular_cells,
                               .radial_cells = radial_cells,
                               .cube_ncells_i = cartesian_ncells_i,
                               .cube_ncells_j = cartesian_ncells_j,
                               .cube_ncells_k = cartesian_ncells_k,
                               .inner_boundary = inner_boundary_radius,
                               .outer_boundary = outer_boundary_radius,
                               .patch_overlap = patch_overlap};

    g_patch_system = std::make_unique<PatchSystem>(Llama::make_system(p));

  } else {
    CCTK_VERROR("Unbable to setup unknown patch system \"%s\"", patch_system);
  }

  if (verbose) {
    CCTK_VINFO("Using patch system \"%s\"", patch_system);
  }

  return 0;
}

template <PatchSystems sys, typename PatchParameters>
static inline CCTK_HOST CCTK_DEVICE auto
d2local_dglobal2_dispatch(const PatchParameters &par, int patch,
                          const svec_t &a) -> std_tuple<svec_t, jac_t, djac_t> {
  if constexpr (sys == PatchSystems::cartesian) {
    return Cartesian::d2local_dglobal2(par, patch, a);
  } else if constexpr (sys == PatchSystems::cubed_spehre) {
    return CubedSphere::d2local_dglobal2(par, patch, a);
  } else if constexpr (sys == PatchSystems::thornburg06) {
    return Thornburg06::d2local_dglobal2(par, patch, a);
  } else if constexpr (sys == PatchSystems::two_cubes) {
    return TwoCubes::d2local_dglobal2(par, patch, a);
  } else if constexpr (sys == PatchSystems::llama) {
    return Llama::d2local_dglobal2(par, patch, a);
  }
}

template <PatchSystems sys, typename PatchParameters>
static inline void coordinate_setup_kernel(cGH *cctkGH, PatchParameters par) {
  DECLARE_CCTK_ARGUMENTSX_CapyrX_MultiPatch_Coordinates_Setup;

  using namespace Loop;

  grid.loop_all_device<0, 0, 0>(
      grid.nghostzones, [=] CCTK_HOST CCTK_DEVICE(
                            const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const svec_t a{p.x, p.y, p.z};

        const auto d2J_tuple{d2local_dglobal2_dispatch<sys>(par, p.patch, a)};

        const auto &x{std::get<0>(d2J_tuple)};
        const auto &J{std::get<1>(d2J_tuple)};
        const auto &dJ{std::get<2>(d2J_tuple)};

        vcoordx(p.I) = x(0);
        vcoordy(p.I) = x(1);
        vcoordz(p.I) = x(2);

        vJ_da_dx(p.I) = J(0)(0);
        vJ_da_dy(p.I) = J(0)(1);
        vJ_da_dz(p.I) = J(0)(2);
        vJ_db_dx(p.I) = J(1)(0);
        vJ_db_dy(p.I) = J(1)(1);
        vJ_db_dz(p.I) = J(1)(2);
        vJ_dc_dx(p.I) = J(2)(0);
        vJ_dc_dy(p.I) = J(2)(1);
        vJ_dc_dz(p.I) = J(2)(2);

        vdJ_d2a_dxdx(p.I) = dJ(0)(0, 0);
        vdJ_d2a_dxdy(p.I) = dJ(0)(0, 1);
        vdJ_d2a_dxdz(p.I) = dJ(0)(0, 2);
        vdJ_d2a_dydy(p.I) = dJ(0)(1, 1);
        vdJ_d2a_dydz(p.I) = dJ(0)(1, 2);
        vdJ_d2a_dzdz(p.I) = dJ(0)(2, 2);
        vdJ_d2b_dxdx(p.I) = dJ(1)(0, 0);
        vdJ_d2b_dxdy(p.I) = dJ(1)(0, 1);
        vdJ_d2b_dxdz(p.I) = dJ(1)(0, 2);
        vdJ_d2b_dydy(p.I) = dJ(1)(1, 1);
        vdJ_d2b_dydz(p.I) = dJ(1)(1, 2);
        vdJ_d2b_dzdz(p.I) = dJ(1)(2, 2);
        vdJ_d2c_dxdx(p.I) = dJ(2)(0, 0);
        vdJ_d2c_dxdy(p.I) = dJ(2)(0, 1);
        vdJ_d2c_dxdz(p.I) = dJ(2)(0, 2);
        vdJ_d2c_dydy(p.I) = dJ(2)(1, 1);
        vdJ_d2c_dydz(p.I) = dJ(2)(1, 2);
        vdJ_d2c_dzdz(p.I) = dJ(2)(2, 2);
      });

#ifdef CCTK_DEBUG
  // mp_slave_4.md §6 instrumentation: dump every ghost-zone vertex_coords
  // value immediately after this basegrid-time write -- before any
  // interpatch sync has run, in particular before
  // CapyrX::MultiPatch1_Interpolate's Step 1 cache rebuild ever reads
  // CoordinatesX::vcoordx/y/z (see that function's GHOSTCOORD log,
  // CapyrX_MultiPatch/src/interpolate.cxx). Joining BASEGRID_COORD against
  // GHOSTCOORD on (patch,level,component,I) tests whether the cache-rebuild's
  // coordinate read is simply this un-corrected, single-patch-chart
  // extrapolation (i.e. no interpatch correction of CoordinatesX's own
  // ghosts had run yet at that point) or something that already differs from
  // it. This loop is host-only (not `_device`) and re-reads the GF through
  // its ordinary accessor, so it is safe to add a std::cerr call here
  // regardless of whether this translation unit is also built for CUDA.
  //
  // THE RESULT THIS WAS BUILT FOR IS RETRACTED, AND THIS NOTE IS HERE SO NOBODY
  // RE-DERIVES IT (BUGFIX_TODO.md B10).  mp_slave_5.md, confirmed exhaustively
  // over the full 696-cell set in mp_slave_6.md: `MultiPatch_Interpolate` never
  // resyncs `CoordinatesX` at all, and the ghost coordinate is byte-identical
  // from this basegrid write through the cache rebuild to the final output --
  // 52504/52504.  The "88% route-to-cartesian staleness anomaly" was an
  // unapplied `+nghostzones` index offset in the analysis scripts, reproduced
  // exactly on both published examples.  The instrument is kept because the
  // join it supports (BASEGRID_COORD x GHOSTCOORD on patch/level/component/I)
  // is the cheapest way to re-establish that, not because the anomaly is open.
  //
  // COST WHEN ON, measured: one line per ghost-zone vertex per component --
  // 14500 on `color.par`, 35440 on `color_ghost.par`
  // (evidence/fix/b10/before/h_report.txt).  Read it at `OMP_NUM_THREADS=1` and
  // `MPIEXEC=none`; see the note on the same hazard in interpolate.cxx.
  {
    static const bool log_donors = std::getenv("CAPYRX_LOG_DONORS") != nullptr;
    if (log_donors) {
      grid.loop_bnd<0, 0, 0>(grid.nghostzones, [&](const Loop::PointDesc &p) {
        std::cerr << "BASEGRID_COORD patch=" << p.patch << " level=" << p.level
                  << " component=" << p.component << " I=(" << p.I[0] << ","
                  << p.I[1] << "," << p.I[2] << ")"
                  << " x=" << std::setprecision(17) << vcoordx(p.I)
                  << " y=" << vcoordy(p.I) << " z=" << vcoordz(p.I) << "\n";
      });
    }
  }
#endif

  grid.loop_all_device<1, 1, 1>(
      grid.nghostzones, [=] CCTK_HOST CCTK_DEVICE(
                            const PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        const svec_t a{p.x, p.y, p.z};

        const auto d2J_tuple{d2local_dglobal2_dispatch<sys>(par, p.patch, a)};

        const auto &x{std::get<0>(d2J_tuple)};
        const auto &J{std::get<1>(d2J_tuple)};

        const auto detJ{J(0)(0) * (J(1)(1) * J(2)(2) - J(1)(2) * J(2)(1)) +
                        J(0)(1) * (J(1)(2) * J(2)(0) - J(1)(0) * J(2)(2)) +
                        J(0)(2) * (J(1)(0) * J(2)(1) - J(1)(1) * J(2)(0))};

        ccoordx(p.I) = x(0);
        ccoordy(p.I) = x(1);
        ccoordz(p.I) = x(2);

        cvol(p.I) = (p.dx * p.dy * p.dz) * detJ;
      });
}

extern "C" void CapyrX_MultiPatch_Coordinates_Setup(CCTK_ARGUMENTS) {
#ifdef __CUDACC__
  const nvtxRangeId_t range =
      nvtxRangeStartA("CapyrX::CapyrX_MultiPatch_Coordinates_Setup");
#endif

  DECLARE_CCTK_PARAMETERS;

  using namespace Loop;

  switch (g_patch_system->id_tag) {

  case PatchSystems::none:
    break;

  case PatchSystems::cartesian: {
    Cartesian::PatchParams par{
        .ncells_i = cartesian_ncells_i,
        .ncells_j = cartesian_ncells_j,
        .ncells_k = cartesian_ncells_k,

        .xmin = cartesian_xmin,
        .ymin = cartesian_ymin,
        .zmin = cartesian_zmin,

        .xmax = cartesian_xmax,
        .ymax = cartesian_ymax,
        .zmax = cartesian_zmax,
    };
    coordinate_setup_kernel<PatchSystems::cartesian>(cctkGH, par);
    break;
  }

  case PatchSystems::cubed_spehre: {
    CubedSphere::PatchParams par{.angular_cells = angular_cells,
                                 .radial_cells = radial_cells,
                                 .inner_boundary = inner_boundary_radius,
                                 .outer_boundary = outer_boundary_radius,
                                 .patch_overlap = patch_overlap};

    coordinate_setup_kernel<PatchSystems::cubed_spehre>(cctkGH, par);
    break;
  }

  case PatchSystems::thornburg06: {
    const Thornburg06::PatchParams par{.angular_cells = angular_cells,
                                       .radial_cells = radial_cells,
                                       .inner_boundary = inner_boundary_radius,
                                       .outer_boundary = outer_boundary_radius,
                                       .patch_overlap = patch_overlap};
    coordinate_setup_kernel<PatchSystems::thornburg06>(cctkGH, par);
    break;
  }

  case PatchSystems::two_cubes: {
    const TwoCubes::PatchParams par{.ncells_x = cartesian_ncells_i,
                                    .ncells_y = cartesian_ncells_j,
                                    .ncells_z = cartesian_ncells_k,

                                    .xmin = cartesian_xmin,
                                    .ymin = cartesian_ymin,
                                    .zmin = cartesian_zmin,

                                    .xmax = cartesian_xmax,
                                    .ymax = cartesian_ymax,
                                    .zmax = cartesian_zmax,

                                    .bend = two_cubes_bend,

                                    .patch_overlap = patch_overlap};
    coordinate_setup_kernel<PatchSystems::two_cubes>(cctkGH, par);
    break;
  }

  case PatchSystems::llama: {
    const Llama::PatchParams par{.angular_cells = angular_cells,
                                 .radial_cells = radial_cells,
                                 .cube_ncells_i = cartesian_ncells_i,
                                 .cube_ncells_j = cartesian_ncells_j,
                                 .cube_ncells_k = cartesian_ncells_k,
                                 .inner_boundary = inner_boundary_radius,
                                 .outer_boundary = outer_boundary_radius,
                                 .patch_overlap = patch_overlap};
    coordinate_setup_kernel<PatchSystems::llama>(cctkGH, par);
    break;
  }

  default:
    CCTK_VERROR("Unable to setup coordinates for unknown patch system");
    break;
  }

#ifdef __CUDACC__
  nvtxRangeEnd(range);
#endif
}

extern "C" void CapyrX_MultiPatch_Check_Parameters(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_CapyrX_MultiPatch_Check_Parameters;
  DECLARE_CCTK_PARAMETERS;

  if (CCTK_Equals(patch_system, "Cubed sphere")) {
    // Make sure the patch sizes will produce mathematicall well defined
    // coordinate transformations
    const auto cubed_sphere_radius_condition{
        outer_boundary_radius - 4.0 * inner_boundary_radius > -1.0e-8};

    if (!cubed_sphere_radius_condition) {
      CCTK_VERROR("When using the \"Cubed sphere\" patch system, please make "
                  "sure that that outer_boundary_radius >= 4 * "
                  "inner_boundary_radius.");
    }

    // Since I can't directly read CarpetX's interpolation_order parameter, I
    // will have to read it like this
    const auto interpolation_order_param_ptr =
        CCTK_ParameterGet("interpolation_order", "CarpetX", nullptr);

    if (interpolation_order_param_ptr == nullptr) {
      CCTK_ERROR("Unable to read parameter interpolation_order from CarpetX");
    }

    const auto interpolation_order_param_val =
        *static_cast<const CCTK_INT *>(interpolation_order_param_ptr);

    // Make sure we have a confortable ammount of cell overlaps
    using std::ceil;
    const auto required_overlap =
        static_cast<CCTK_INT>(ceil(interpolation_order_param_val / 2.0));
    const auto enough_overlap = patch_overlap >= required_overlap;

    if (!enough_overlap) {
      CCTK_VERROR("The requested ammount of overlapping patch cells (%d) is "
                  "not enough to honor the requested interpolation order of "
                  "%d. Increase the patch overlap to at least %d",
                  patch_overlap, interpolation_order_param_val,
                  required_overlap);
    }

    // The inner ghost corner minimizes t = (1+c)/2 and maximizes q = a^2+b^2.
    // Clear the cell-count denominators to avoid rounding at equality.
    const CCTK_REAL n = angular_cells;
    const CCTK_REAL overlap = patch_overlap;
    const auto a_num = n + 2 * (overlap + cctk_nghostzones[0]);
    const auto b_num = n + 2 * (overlap + cctk_nghostzones[1]);
    const auto depth = overlap + cctk_nghostzones[2];
    const auto q_num = a_num * a_num + b_num * b_num;
    const auto scale = radial_cells * n * n;
    const auto dr = outer_boundary_radius - inner_boundary_radius;
    const auto inner_num = radial_cells * inner_boundary_radius;

    // The wedge scale (r0 + dr*t)/sqrt(1 + q*t) and its t derivative
    // must both stay positive throughout the extended patch.
    const char *failure = nullptr;
    if (scale <= depth * q_num) {
      failure = "nonpositive square-root argument";
    } else if (inner_num <= dr * depth) {
      failure = "collapsed radial layer";
    } else if (2 * dr * scale <= q_num * (inner_num + dr * depth)) {
      failure = "singular or folded radial map";
    }
    if (failure) {
      CCTK_VERROR("Invalid Cubed sphere wedge including ghost zones (%s). "
                  "Got angular_cells=%d, radial_cells=%d, patch_overlap=%d, "
                  "ghost widths=(%d,%d,%d), inner_boundary_radius=%g, "
                  "outer_boundary_radius=%g. Increase the resolution or "
                  "reduce the ghost or overlap width.",
                  failure, int(angular_cells), int(radial_cells),
                  int(patch_overlap), cctk_nghostzones[0], cctk_nghostzones[1],
                  cctk_nghostzones[2], double(inner_boundary_radius),
                  double(outer_boundary_radius));
    }
  } else if (CCTK_Equals(patch_system, "Thornburg06")) {
    const auto interpolation_order_param_ptr =
        CCTK_ParameterGet("interpolation_order", "CarpetX", nullptr);
    if (interpolation_order_param_ptr == nullptr) {
      CCTK_ERROR("Unable to read parameter interpolation_order from CarpetX");
    }
    const auto interpolation_order_param_val =
        *static_cast<const CCTK_INT *>(interpolation_order_param_ptr);

    // Measured, not derived: with ghost widths 2-4 and 16-40 angular cells,
    // this overlap kept every interpatch stencil inside the donor's interior.
    using std::ceil;
    const auto suggested_overlap{
        interpolation_order_param_val <= 1
            ? CCTK_INT{0}
            : static_cast<CCTK_INT>(ceil(interpolation_order_param_val / 2.0))};
    if (patch_overlap < suggested_overlap) {
      CCTK_VWARN(CCTK_WARN_ALERT,
                 "patch_overlap = %d may be too small for the \"Thornburg06\" "
                 "patch system at interpolation order %d. If it is, the run "
                 "aborts at the first interpatch SYNC with \"Interpolation "
                 "anchor is not allowed\". patch_overlap >= %d avoids this.",
                 int(patch_overlap), int(interpolation_order_param_val),
                 int(suggested_overlap));
    }
  } else if (CCTK_Equals(patch_system, "Llama")) {
    // Faithful Llama uses a dual-evolved interior overlap (Llama's
    // additional_overlap_size = ceil(order/2); e.g. 2 at order 4, 3 at order
    // 5), NOT zero overlap, so every interpatch ghost lands in the donor
    // patch's evolved interior. The overlap width is checked against
    // ceil(order/2) below (after the order is read), mirroring the cubed_sphere
    // rule. slave_overlap must stay off: Llama dual-evolves the band, it does
    // not slave it.
    if (slave_overlap) {
      CCTK_ERROR("The \"Llama\" patch system requires slave_overlap = no; it "
                 "dual-evolves its overlap band, it does not slave it.");
    }

    // interpolation_order and ghost width are CarpetX parameters; read them the
    // same indirect way as the cubed_sphere branch above.
    const auto interpolation_order_param_ptr =
        CCTK_ParameterGet("interpolation_order", "CarpetX", nullptr);
    if (interpolation_order_param_ptr == nullptr) {
      CCTK_ERROR("Unable to read parameter interpolation_order from CarpetX");
    }
    const auto interpolation_order_param_val =
        *static_cast<const CCTK_INT *>(interpolation_order_param_ptr);

    // Assumes 4th-order evolution. CapyrX_MultiPatch cannot read the evolution
    // thorn's FD order, so this is a fixed constant: re-tune it by hand if the
    // evolution order changes (design 9.4).
    constexpr CCTK_INT required_interpolation_order{4};
    if (interpolation_order_param_val < required_interpolation_order) {
      CCTK_VERROR("The \"Llama\" patch system requires CarpetX "
                  "interpolation_order >= %d (got %d).",
                  int(required_interpolation_order),
                  int(interpolation_order_param_val));
    }

    // The evolved overlap band must be at least ceil(order/2) wide so a
    // centered interpolation stencil for any interpatch ghost stays inside the
    // donor patch's evolved interior (the condition Llama meets via
    // additional_overlap_size). Same rule as the cubed_sphere branch above.
    using std::ceil;
    const auto required_overlap =
        static_cast<CCTK_INT>(ceil(interpolation_order_param_val / 2.0));
    if (patch_overlap < required_overlap) {
      CCTK_VERROR("The \"Llama\" patch system requires patch_overlap >= %d "
                  "(ceil(interpolation_order/2) for order %d); got %d. The "
                  "interpatch coupling is a dual-evolved overlap band, not a "
                  "bare ghost band.",
                  int(required_overlap), int(interpolation_order_param_val),
                  int(patch_overlap));
    }

    // ghost_size == -1 means "use ghost_size_{x,y,z}"; take the min of the
    // three axis widths so a per-axis config cannot silently pass against -1.
    const auto ghost_size_param_ptr =
        CCTK_ParameterGet("ghost_size", "CarpetX", nullptr);
    if (ghost_size_param_ptr == nullptr) {
      CCTK_ERROR("Unable to read parameter ghost_size from CarpetX");
    }
    auto ghost_width{*static_cast<const CCTK_INT *>(ghost_size_param_ptr)};

    if (ghost_width == -1) {
      const auto gx_ptr = CCTK_ParameterGet("ghost_size_x", "CarpetX", nullptr);
      const auto gy_ptr = CCTK_ParameterGet("ghost_size_y", "CarpetX", nullptr);
      const auto gz_ptr = CCTK_ParameterGet("ghost_size_z", "CarpetX", nullptr);
      if (gx_ptr == nullptr || gy_ptr == nullptr || gz_ptr == nullptr) {
        CCTK_ERROR("Unable to read parameter ghost_size_{x,y,z} from CarpetX");
      }
      const auto gx{*static_cast<const CCTK_INT *>(gx_ptr)};
      const auto gy{*static_cast<const CCTK_INT *>(gy_ptr)};
      const auto gz{*static_cast<const CCTK_INT *>(gz_ptr)};
      using std::min;
      ghost_width = min(gx, min(gy, gz));
    }

    // Need >= max(4th-order FD half-width 2, 6th-order KO half-width 3,
    // ceil(interp_order/2) = 2). This is the per-patch stencil-halo requirement
    // (independent of the interpatch overlap width checked above).
    constexpr CCTK_INT required_ghost_width{3};
    if (ghost_width < required_ghost_width) {
      CCTK_VERROR("The \"Llama\" patch system requires CarpetX ghost width >= "
                  "%d (got %d).",
                  int(required_ghost_width), int(ghost_width));
    }

    // The cube's interpatch ghosts are interpolated from the wedges, so its
    // outermost ghost corner must lie inside the outer sphere; beyond it the
    // radial donor stencil leaves the wedge and the run aborts in find_anchor.
    using std::max;
    using std::min;
    using std::sqrt;
    const auto cube_delta{
        2 * inner_boundary_radius /
        max(CCTK_REAL(1),
            CCTK_REAL(min(cartesian_ncells_i,
                          min(cartesian_ncells_j, cartesian_ncells_k))))};
    const auto cube_ghost_corner_radius{
        sqrt(CCTK_REAL{3.0}) *
        (inner_boundary_radius + (patch_overlap + ghost_width) * cube_delta)};
    if (cube_ghost_corner_radius >= outer_boundary_radius) {
      CCTK_VERROR("The \"Llama\" patch system requires outer_boundary_radius > "
                  "sqrt(3)*(inner_boundary_radius + (patch_overlap + "
                  "ghost_width)*cube_spacing) = %g so the cube's outermost "
                  "interpatch ghost point lies inside the wedges (got %g).",
                  double(cube_ghost_corner_radius),
                  double(outer_boundary_radius));
    }
  }
}

// The unit tests build their patch system from the parameters themselves, so
// they cover the running grid only if it is the same system.
static auto check_same_system(const PatchSystem &tested) -> bool {
  const auto &running{*g_patch_system};
  if (running.patches.size() != tested.patches.size()) {
    CCTK_VINFO("Patch system check \033[1;31mFAILED\033[0m: %d patches "
               "running, %d tested",
               int(running.patches.size()), int(tested.patches.size()));
    return false;
  }

  bool pass{true};
  for (std::size_t p = 0; p < tested.patches.size(); ++p) {
    const auto &a{tested.patches.at(p)};
    const auto &b{running.patches.at(p)};
    bool same{true};
    for (int d = 0; d < dim; ++d) {
      same = same && a.ncells[d] == b.ncells[d] && a.xmin[d] == b.xmin[d] &&
             a.xmax[d] == b.xmax[d];
      for (int s = 0; s < 2; ++s) {
        same = same &&
               a.faces[s][d].is_outer_boundary ==
                   b.faces[s][d].is_outer_boundary &&
               a.faces[s][d].other_patch == b.faces[s][d].other_patch;
      }
    }
    if (!same) {
      CCTK_VINFO("Patch system check \033[1;31mFAILED\033[0m on patch %d: "
                 "running [%g, %g] x [%g, %g] x [%g, %g], tested [%g, %g] x "
                 "[%g, %g] x [%g, %g]",
                 int(p), double(b.xmin[0]), double(b.xmax[0]),
                 double(b.xmin[1]), double(b.xmax[1]), double(b.xmin[2]),
                 double(b.xmax[2]), double(a.xmin[0]), double(a.xmax[0]),
                 double(a.xmin[1]), double(a.xmax[1]), double(a.xmin[2]),
                 double(a.xmax[2]));
      pass = false;
    }
  }
  return pass;
}

// The aliased MultiPatch1_{Local,Global}2 functions have no runtime callers,
// so a patch system missing from their switches would go unnoticed otherwise.
static auto check_dispatch_roundtrip() -> bool {
  const auto &patches{g_patch_system->patches};
  const CCTK_INT n{static_cast<CCTK_INT>(patches.size())};

  std::vector<CCTK_INT> in_patch(n), out_patch(n);
  std::vector<CCTK_REAL> in_lx(n), in_ly(n), in_lz(n);
  std::vector<CCTK_REAL> gx(n), gy(n), gz(n);
  std::vector<CCTK_REAL> out_lx(n), out_ly(n), out_lz(n);

  for (CCTK_INT i = 0; i < n; ++i) {
    const auto &patch{patches.at(i)};
    in_patch[i] = i;
    in_lx[i] = (patch.xmin[0] + patch.xmax[0]) / 2;
    in_ly[i] = (patch.xmin[1] + patch.xmax[1]) / 2;
    in_lz[i] = (patch.xmin[2] + patch.xmax[2]) / 2;
  }

  MultiPatch1_LocalToGlobal2(n, in_patch.data(), in_lx.data(), in_ly.data(),
                             in_lz.data(), gx.data(), gy.data(), gz.data());
  MultiPatch1_GlobalToLocal2(n, gx.data(), gy.data(), gz.data(),
                             out_patch.data(), out_lx.data(), out_ly.data(),
                             out_lz.data());

  bool pass{true};
  for (CCTK_INT i = 0; i < n; ++i) {
    const bool ok{out_patch[i] == in_patch[i] &&
                  std::fabs(out_lx[i] - in_lx[i]) < 1e-10 &&
                  std::fabs(out_ly[i] - in_ly[i]) < 1e-10 &&
                  std::fabs(out_lz[i] - in_lz[i]) < 1e-10};
    if (!ok) {
      CCTK_VINFO("Dispatch round trip \033[1;31mFAILED\033[0m for patch %d: "
                 "recovered patch %d local (%.16f, %.16f, %.16f)",
                 int(in_patch[i]), int(out_patch[i]), out_lx[i], out_ly[i],
                 out_lz[i]);
      pass = false;
    }
  }

  return pass;
}

extern "C" void CapyrX_MultiPatch_Run_Unit_Tests(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;

  if (verbose && !CCTK_EQUALS(patch_system, "none")) {
    CCTK_VINFO("Running internal unit tests for patch \"%s\"", patch_system);
  }

  bool pass = false;

  if (CCTK_EQUALS(patch_system, "none")) {
    return;

  } else if (CCTK_EQUALS(patch_system, "Cartesian")) {
    Cartesian::PatchParams par{
        .ncells_i = cartesian_ncells_i,
        .ncells_j = cartesian_ncells_j,
        .ncells_k = cartesian_ncells_k,

        .xmin = cartesian_xmin,
        .ymin = cartesian_ymin,
        .zmin = cartesian_zmin,

        .xmax = cartesian_xmax,
        .ymax = cartesian_ymax,
        .zmax = cartesian_zmax,
    };

    pass = Cartesian::unit_test(test_repetitions, test_seed, par);
    pass = check_same_system(Cartesian::make_system(par)) && pass;

  } else if (CCTK_EQUALS(patch_system, "Cubed sphere")) {
    CubedSphere::PatchParams par{.angular_cells = angular_cells,
                                 .radial_cells = radial_cells,
                                 .inner_boundary = inner_boundary_radius,
                                 .outer_boundary = outer_boundary_radius,
                                 .patch_overlap = patch_overlap};

    pass = CubedSphere::unit_test(test_repetitions, test_seed, par);
    pass = check_same_system(CubedSphere::make_system(par)) && pass;

  } else if (CCTK_EQUALS(patch_system, "Thornburg06")) {
    Thornburg06::PatchParams par{.angular_cells = angular_cells,
                                 .radial_cells = radial_cells,
                                 .inner_boundary = inner_boundary_radius,
                                 .outer_boundary = outer_boundary_radius,
                                 .patch_overlap = patch_overlap};

    pass = Thornburg06::unit_test(test_repetitions, test_seed, par);
    pass = check_same_system(Thornburg06::make_system(par)) && pass;

  } else if (CCTK_EQUALS(patch_system, "TwoCubes")) {
    const TwoCubes::PatchParams par{.ncells_x = cartesian_ncells_i,
                                    .ncells_y = cartesian_ncells_j,
                                    .ncells_z = cartesian_ncells_k,

                                    .xmin = cartesian_xmin,
                                    .ymin = cartesian_ymin,
                                    .zmin = cartesian_zmin,

                                    .xmax = cartesian_xmax,
                                    .ymax = cartesian_ymax,
                                    .zmax = cartesian_zmax,

                                    .bend = two_cubes_bend,

                                    .patch_overlap = patch_overlap};
    pass = TwoCubes::unit_test(test_repetitions, test_seed, par);
    pass = check_same_system(TwoCubes::make_system(par)) && pass;

  } else if (CCTK_EQUALS(patch_system, "Llama")) {
    const Llama::PatchParams par{.angular_cells = angular_cells,
                                 .radial_cells = radial_cells,
                                 .cube_ncells_i = cartesian_ncells_i,
                                 .cube_ncells_j = cartesian_ncells_j,
                                 .cube_ncells_k = cartesian_ncells_k,
                                 .inner_boundary = inner_boundary_radius,
                                 .outer_boundary = outer_boundary_radius,
                                 .patch_overlap = patch_overlap};

    pass = Llama::unit_test(test_repetitions, test_seed, par);
    pass = check_same_system(Llama::make_system(par)) && pass;

  } else {
    CCTK_VERROR(
        "Cannot run internal unit tests for unknown patch system \"%s\"",
        patch_system);
  }

  pass = check_dispatch_roundtrip() && pass;

  if (pass) {
    CCTK_VINFO("Internal unit tests for patch \"%s\" have PASSED",
               patch_system);
  } else {
    CCTK_VERROR("Internal unit tests for patch \"%s\" have FAILED",
                patch_system);
  }
}

} // namespace CapyrX::MultiPatch
