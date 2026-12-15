#include <cctk.h>
#include <cctk_Arguments.h>

#include <loop.hxx>

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace CapyrX::TestOuterBC {

namespace {

constexpr int ncategories = 4;
const char *const category_names[ncategories] = {
    "valid", "interpatch ghost", "interpatch+outer ghost", "outer ghost"};

// A clean nan_test point is written as exactly 1, but a receiver interpolated
// from clean donors carries the roundoff of its weights.
constexpr CCTK_REAL clean_tolerance = 1.0e-8;

struct Stats {
  std::array<long long, ncategories> npoints{};
  std::array<long long, ncategories> nan_injected{};
  std::array<long long, ncategories> nan_cleaned{};
  std::array<long long, ncategories> nan_leaked{};
  std::array<long long, ncategories> nan_bad_value{};
  std::array<long long, ncategories> smooth_nonfinite{};
  long long expected_npoints{0};

  std::array<double, ncategories> smooth_sum_error{};
  std::array<double, ncategories> smooth_max_error{};

  void merge(const Stats &other) {
    for (int c = 0; c < ncategories; ++c) {
      npoints[c] += other.npoints[c];
      nan_injected[c] += other.nan_injected[c];
      nan_cleaned[c] += other.nan_cleaned[c];
      nan_leaked[c] += other.nan_leaked[c];
      nan_bad_value[c] += other.nan_bad_value[c];
      smooth_nonfinite[c] += other.smooth_nonfinite[c];
      smooth_sum_error[c] += other.smooth_sum_error[c];
      smooth_max_error[c] =
          std::max(smooth_max_error[c], other.smooth_max_error[c]);
    }
    expected_npoints += other.expected_npoints;
  }
};

Stats stats;

} // namespace

extern "C" void CapyrX_TestOuterBC_Check_Parameters(CCTK_ARGUMENTS) {
  int type;
  const void *const ptr = CCTK_ParameterGet("max_num_levels", "CarpetX", &type);
  if (ptr == nullptr || type != PARAMETER_INT) {
    CCTK_ERROR("Cannot read the parameter CarpetX::max_num_levels");
  }
  const CCTK_INT max_num_levels = *static_cast<const CCTK_INT *>(ptr);
  if (max_num_levels > 1) {
    CCTK_VERROR("CarpetX::max_num_levels = %d, but CapyrX_TestOuterBC "
                "supports only a single refinement level. Its statistics "
                "count each point in the box that owns it, which assumes "
                "that every box face is either a patch boundary or shared "
                "with another box of the same level; a refinement boundary "
                "is neither. Set CarpetX::max_num_levels = 1.",
                int(max_num_levels));
  }
}

extern "C" void CapyrX_TestOuterBC_ResetStats(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_CapyrX_TestOuterBC_ResetStats;
  stats = Stats{};
}

// Host loop: this test runs on CPUs only.
extern "C" void CapyrX_TestOuterBC_AccumulateStats(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_CapyrX_TestOuterBC_AccumulateStats;

  std::array<CCTK_INT, 2 * Loop::dim> is_interpatch_face{};
  if (CCTK_IsFunctionAliased("MultiPatch_GetBoundarySpecification2")) {
    MultiPatch_GetBoundarySpecification2(grid.patch, 2 * Loop::dim,
                                         is_interpatch_face.data());
  }

  Stats local;

  // The tile holding the patch's first point adds the patch's point total,
  // which ReportStats compares against the per-category counts.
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
    bool beyond_interpatch = false, beyond_outer = false;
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
      if (gi < ng) {
        (is_interpatch_face[2 * d] ? beyond_interpatch : beyond_outer) = true;
      }
      if (gi >= grid.gsh[d] - ng) {
        (is_interpatch_face[2 * d + 1] ? beyond_interpatch : beyond_outer) =
            true;
      }
    }
    const int c =
        !beyond_interpatch ? (beyond_outer ? 3 : 0) : (beyond_outer ? 2 : 1);

    ++local.npoints[c];

    const CCTK_REAL pre = nan_test_pre(p.I);
    const CCTK_REAL post = nan_test(p.I);
    if (std::isnan(pre)) {
      ++local.nan_injected[c];
      if (!std::isnan(post)) {
        ++local.nan_cleaned[c];
      }
    } else if (std::isnan(post)) {
      ++local.nan_leaked[c];
    }
    if (std::isfinite(post) && std::fabs(post - 1) > clean_tolerance) {
      ++local.nan_bad_value[c];
    }

    const CCTK_REAL err = std::fabs(smooth(p.I) - smooth_pre(p.I));
    if (!std::isfinite(err)) {
      ++local.smooth_nonfinite[c];
    } else {
      local.smooth_sum_error[c] += err;
      local.smooth_max_error[c] = std::max(local.smooth_max_error[c], err);
    }
  });

#pragma omp critical(CapyrX_TestOuterBC_stats)
  stats.merge(local);
}

extern "C" void CapyrX_TestOuterBC_ReportStats(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_CapyrX_TestOuterBC_ReportStats;

  std::vector<long long> counts;
  for (const auto *const a :
       {&stats.npoints, &stats.nan_injected, &stats.nan_cleaned,
        &stats.nan_leaked, &stats.nan_bad_value, &stats.smooth_nonfinite}) {
    counts.insert(counts.end(), a->begin(), a->end());
  }
  counts.push_back(stats.expected_npoints);
  MPI_Allreduce(MPI_IN_PLACE, counts.data(), counts.size(), MPI_LONG_LONG,
                MPI_SUM, MPI_COMM_WORLD);
  auto it = counts.begin();
  for (auto *const a :
       {&stats.npoints, &stats.nan_injected, &stats.nan_cleaned,
        &stats.nan_leaked, &stats.nan_bad_value, &stats.smooth_nonfinite}) {
    std::copy(it, it + ncategories, a->begin());
    it += ncategories;
  }
  stats.expected_npoints = *it;
  MPI_Allreduce(MPI_IN_PLACE, stats.smooth_sum_error.data(), ncategories,
                MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce(MPI_IN_PLACE, stats.smooth_max_error.data(), ncategories,
                MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

  long long total = 0;
  for (int c = 0; c < ncategories; ++c) {
    total += stats.npoints[c];
  }
  if (total != stats.expected_npoints) {
    CCTK_VERROR("Counted %lld points, but the patches hold %lld: some points "
                "were counted in more than one box, or in none",
                total, stats.expected_npoints);
  }

  CCTK_VINFO("Outer-boundary statistics after SYNC:");
  for (int c = 0; c < ncategories; ++c) {
    CCTK_VINFO("  %-23s points %8lld  nan: injected %6lld cleaned %6lld "
               "leaked %6lld bad %6lld  smooth: max %.3e sum %.3e "
               "nonfinite %lld",
               category_names[c], stats.npoints[c], stats.nan_injected[c],
               stats.nan_cleaned[c], stats.nan_leaked[c],
               stats.nan_bad_value[c], stats.smooth_max_error[c],
               stats.smooth_sum_error[c], stats.smooth_nonfinite[c]);
  }

  for (int c = 0; c < ncategories; ++c) {
    npoints[c] = stats.npoints[c];
    nan_injected[c] = stats.nan_injected[c];
    nan_cleaned[c] = stats.nan_cleaned[c];
    nan_leaked[c] = stats.nan_leaked[c];
    nan_bad_value[c] = stats.nan_bad_value[c];
    smooth_max_error[c] = stats.smooth_max_error[c];
    smooth_sum_error[c] = stats.smooth_sum_error[c];
    smooth_nonfinite[c] = stats.smooth_nonfinite[c];
  }
}

} // namespace CapyrX::TestOuterBC
