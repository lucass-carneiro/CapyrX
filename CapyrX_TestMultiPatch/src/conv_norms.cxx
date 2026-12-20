#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop.hxx>

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace CapyrX::TestMultiPatch {

namespace {

constexpr int nquantities = 4;
const char *const quantity_names[nquantities] = {
    "interp, face ghosts", "interp, edge ghosts", "first derivatives",
    "second derivatives"};

struct Norms {
  std::array<long long, nquantities> count{};
  std::array<double, nquantities> sumsq{};
  std::array<double, nquantities> max{};
  long long outer_errors{0};
  long long npoints{0};
  long long expected_npoints{0};

  void add(const int q, const CCTK_REAL v) {
    ++count[q];
    sumsq[q] += v * v;
    max[q] = std::max(max[q], double(std::fabs(v)));
  }

  void merge(const Norms &other) {
    for (int q = 0; q < nquantities; ++q) {
      count[q] += other.count[q];
      sumsq[q] += other.sumsq[q];
      max[q] = std::max(max[q], other.max[q]);
    }
    outer_errors += other.outer_errors;
    npoints += other.npoints;
    expected_npoints += other.expected_npoints;
  }
};

Norms norms;

} // namespace

extern "C" void CapyrX_TestMultiPatch_ResetConvNorms(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_CapyrX_TestMultiPatch_ResetConvNorms;
  norms = Norms{};
}

// Host loop: this test runs on CPUs only.
extern "C" void CapyrX_TestMultiPatch_AccumulateConvNorms(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_CapyrX_TestMultiPatch_AccumulateConvNorms;
  DECLARE_CCTK_PARAMETERS;

  std::array<CCTK_INT, 2 * Loop::dim> is_interpatch_face{};
  if (CCTK_IsFunctionAliased("MultiPatch_GetBoundarySpecification2")) {
    MultiPatch_GetBoundarySpecification2(grid.patch, 2 * Loop::dim,
                                         is_interpatch_face.data());
  }

  Norms local;

  bool holds_first_point = true;
  for (int d = 0; d < Loop::dim; ++d) {
    holds_first_point &= grid.lbnd[d] == 0 && grid.tmin[d] == 0;
  }
  if (holds_first_point) {
    long long npatch = 1;
    for (int d = 0; d < Loop::dim; ++d) {
      npatch *= grid.gsh[d];
    }
    local.expected_npoints = npatch;
  }

  grid.loop_all<0, 0, 0>(grid.nghostzones, [&](const Loop::PointDesc &p) {
    // Count a point only in the box that owns it. Box ghosts are owned only
    // where they lie beyond the patch, and a vertex plane shared by two
    // adjacent boxes belongs to the upper one.
    int beyond_interpatch = 0;
    int outer_distance = conv_norms_outer_band;
    for (int d = 0; d < Loop::dim; ++d) {
      const int i = p.I[d];
      const int ng = grid.nghostzones[d];
      const int n = grid.lsh[d];
      if (i < ng && !grid.bbox[0][d]) {
        return;
      }
      if (i >= n - ng - 1 && !grid.bbox[1][d]) {
        return;
      }
      const int gi = i + grid.lbnd[d];
      const int dist_lo = gi - ng;
      const int dist_hi = grid.gsh[d] - ng - 1 - gi;
      if (is_interpatch_face[2 * d]) {
        beyond_interpatch += dist_lo < 0;
      } else {
        outer_distance = std::min(outer_distance, dist_lo);
      }
      if (is_interpatch_face[2 * d + 1]) {
        beyond_interpatch += dist_hi < 0;
      } else {
        outer_distance = std::min(outer_distance, dist_hi);
      }
    }

    ++local.npoints;

    if (outer_distance < 0) {
      // A boundary override here would also change nearby interpatch donors.
      const auto tol = 32 * std::numeric_limits<CCTK_REAL>::epsilon() *
                       std::max(CCTK_REAL(1), std::abs(u(p.I)));
      local.outer_errors += !(interp(p.I) <= tol);
    } else if (beyond_interpatch != 0) {
      local.add(beyond_interpatch == 1 ? 0 : 1, interp(p.I));
    } else if (outer_distance >= conv_norms_outer_band) {
      for (const auto &gf : {dfdx, dfdy, dfdz}) {
        local.add(2, gf(p.I));
      }
      for (const auto &gf : {d2fdx2, d2fdy2, d2fdz2, d2fdxy, d2fdxz, d2fdyz}) {
        local.add(3, gf(p.I));
      }
    }
  });

#pragma omp critical(CapyrX_TestMultiPatch_conv_norms)
  norms.merge(local);
}

extern "C" void CapyrX_TestMultiPatch_ReportConvNorms(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_CapyrX_TestMultiPatch_ReportConvNorms;

  std::vector<long long> counts(norms.count.begin(), norms.count.end());
  counts.push_back(norms.npoints);
  counts.push_back(norms.expected_npoints);
  counts.push_back(norms.outer_errors);
  MPI_Allreduce(MPI_IN_PLACE, counts.data(), counts.size(), MPI_LONG_LONG,
                MPI_SUM, MPI_COMM_WORLD);
  std::copy(counts.begin(), counts.begin() + nquantities, norms.count.begin());
  norms.npoints = counts.at(nquantities);
  norms.expected_npoints = counts.at(nquantities + 1);
  MPI_Allreduce(MPI_IN_PLACE, norms.sumsq.data(), nquantities, MPI_DOUBLE,
                MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, norms.max.data(), nquantities, MPI_DOUBLE,
                MPI_MAX, MPI_COMM_WORLD);

  if (counts.at(nquantities + 2) != 0) {
    CCTK_VERROR(
        "SYNC changed the analytic test data at %lld physical ghost "
        "points. Leave CarpetX boundary conditions unset for test_data.",
        counts.at(nquantities + 2));
  }

  if (norms.npoints != norms.expected_npoints) {
    CCTK_VERROR("Counted %lld points, but the patches hold %lld: some points "
                "were counted in more than one box, or in none",
                norms.npoints, norms.expected_npoints);
  }

  CCTK_VINFO("Convergence norms:");
  for (int q = 0; q < nquantities; ++q) {
    const double rms =
        norms.count[q] > 0 ? std::sqrt(norms.sumsq[q] / norms.count[q]) : 0;
    CCTK_VINFO("  %-20s count %10lld  rms %.6e  max %.6e", quantity_names[q],
               norms.count[q], rms, norms.max[q]);
  }

  for (int q = 0; q < nquantities; ++q) {
    conv_count[q] = norms.count[q];
    conv_sumsq[q] = norms.sumsq[q];
    conv_max[q] = norms.max[q];
  }
}

} // namespace CapyrX::TestMultiPatch
