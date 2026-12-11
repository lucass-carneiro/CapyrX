#include "thornburg06.hxx"
#include "unit_tests.hxx"

#include <cmath>
#include <limits>
#include <random>

namespace CapyrX::MultiPatch::Thornburg06 {

enum class PatchPiece : int {
  plus_x = 0,
  minus_x = 1,

  plus_y = 2,
  minus_y = 3,

  plus_z = 4,
  minus_z = 5,

  unknown = 6
};

static inline CCTK_HOST CCTK_DEVICE auto
get_owner_patch(const PatchParams &par, const svec_t &global_coords)
    -> PatchPiece {
  using std::distance;
  using std::fabs;
  using std::max_element;

  const auto x{global_coords(0)};
  const auto y{global_coords(1)};
  const auto z{global_coords(2)};

  const auto abs_x{fabs(x)};
  const auto abs_y{fabs(y)};
  const auto abs_z{fabs(z)};

  std::array<CCTK_REAL, 3> abs_coords{abs_x, abs_y, abs_z};
  const auto max_coord_idx{distance(
      abs_coords.begin(), max_element(abs_coords.begin(), abs_coords.end()))};

  if (x > 0.0 && max_coord_idx == 0) {
    return PatchPiece::plus_x;
  }

  if (x < 0.0 && max_coord_idx == 0) {
    return PatchPiece::minus_x;
  }

  if (y > 0.0 && max_coord_idx == 1) {
    return PatchPiece::plus_y;
  }

  if (y < 0.0 && max_coord_idx == 1) {
    return PatchPiece::minus_y;
  }

  if (z > 0.0 && max_coord_idx == 2) {
    return PatchPiece::plus_z;
  }

  if (z < 0.0 && max_coord_idx == 2) {
    return PatchPiece::minus_z;
  }

// We don't know where we are. This is unexpected
#if !defined(__CUDACC__) && !defined(__HIP_PLATFORM_AMD__) &&                  \
    !defined(__HIP_PLATFORM_HCC__) && !defined(__INTEL_LLVM_COMPILER)
  CCTK_VINFO("Coordinate triplet (%.16f, %.16f, %.16f) cannot be located "
             "within the simulation domain",
             x, y, z);
#else
  assert(false);
#endif

  return PatchPiece::unknown;
}

CCTK_HOST CCTK_DEVICE auto global2local(const PatchParams &par,
                                        const svec_t &global_coords)
    -> std_tuple<int, svec_t> {
  using std::atan;
  using std::pow;
  using std::sqrt;

  const auto r0{par.inner_boundary};
  const auto r1{par.outer_boundary};

  const auto x{global_coords(0)};
  const auto y{global_coords(1)};
  const auto z{global_coords(2)};

  const auto patch{get_owner_patch(par, global_coords)};

  svec_t local_coords{0.0, 0.0, 0.0};

  switch (patch) {

  case PatchPiece::plus_x:
    local_coords(0) = (4 * atan(z / x)) / M_PI;
    local_coords(1) = (4 * atan(y / x)) / M_PI;
    local_coords(2) =
        (r0 + r1 - 2 * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2))) / (r0 - r1);
    break;

  case PatchPiece::plus_y:
    local_coords(0) = (4 * atan(z / y)) / M_PI;
    local_coords(1) = (-4 * atan(x / y)) / M_PI;
    local_coords(2) =
        (r0 + r1 - 2 * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2))) / (r0 - r1);
    break;

  case PatchPiece::minus_x:
    local_coords(0) = (-4 * atan(z / x)) / M_PI;
    local_coords(1) = (4 * atan(y / x)) / M_PI;
    local_coords(2) =
        (r0 + r1 - 2 * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2))) / (r0 - r1);
    break;

  case PatchPiece::minus_y:
    local_coords(0) = (-4 * atan(z / y)) / M_PI;
    local_coords(1) = (-4 * atan(x / y)) / M_PI;
    local_coords(2) =
        (r0 + r1 - 2 * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2))) / (r0 - r1);
    break;

  case PatchPiece::plus_z:
    local_coords(0) = (-4 * atan(x / z)) / M_PI;
    local_coords(1) = (4 * atan(y / z)) / M_PI;
    local_coords(2) =
        (r0 + r1 - 2 * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2))) / (r0 - r1);
    break;

  case PatchPiece::minus_z:
    local_coords(0) = (-4 * atan(x / z)) / M_PI;
    local_coords(1) = (-4 * atan(y / z)) / M_PI;
    local_coords(2) =
        (r0 + r1 - 2 * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2))) / (r0 - r1);
    break;

  default:
#if !defined(__CUDACC__) && !defined(__HIP_PLATFORM_AMD__) &&                  \
    !defined(__HIP_PLATFORM_HCC__) && !defined(__INTEL_LLVM_COMPILER)
    CCTK_VERROR("Unable to compute global2local: Unknown patch piece");
#else
    assert(false);
#endif
    break;
  }

  return std_make_tuple(static_cast<int>(patch), local_coords);
}

CCTK_HOST CCTK_DEVICE auto local2global(const PatchParams &par, int patch,
                                        const svec_t &local_coords) -> svec_t {
  using std::pow;
  using std::sqrt;
  using std::tan;

  assert(0 <= patch && patch <= (static_cast<int>(PatchPiece::unknown) - 1));

  const auto r0{par.inner_boundary};
  const auto r1{par.outer_boundary};

  const auto a{local_coords(0)};
  const auto b{local_coords(1)};
  const auto c{local_coords(2)};

  svec_t global_coords = {0.0, 0.0, 0.0};

  switch (static_cast<PatchPiece>(patch)) {

  case PatchPiece::plus_x:
    global_coords(0) = ((1 - c) * r0 + (1 + c) * r1) /
                       (2. * sqrt(1 + pow(tan((a * M_PI) / 4.), 2) +
                                  pow(tan((b * M_PI) / 4.), 2)));
    global_coords(1) = (((1 - c) * r0 + (1 + c) * r1) * tan((b * M_PI) / 4.)) /
                       (2. * sqrt(1 + pow(tan((a * M_PI) / 4.), 2) +
                                  pow(tan((b * M_PI) / 4.), 2)));
    global_coords(2) = (((1 - c) * r0 + (1 + c) * r1) * tan((a * M_PI) / 4.)) /
                       (2. * sqrt(1 + pow(tan((a * M_PI) / 4.), 2) +
                                  pow(tan((b * M_PI) / 4.), 2)));
    break;

  case PatchPiece::plus_y:
    global_coords(0) =
        -0.5 * (((1 - c) * r0 + (1 + c) * r1) * tan((b * M_PI) / 4.)) /
        sqrt(1 + pow(tan((a * M_PI) / 4.), 2) + pow(tan((b * M_PI) / 4.), 2));
    global_coords(1) = ((1 - c) * r0 + (1 + c) * r1) /
                       (2. * sqrt(1 + pow(tan((a * M_PI) / 4.), 2) +
                                  pow(tan((b * M_PI) / 4.), 2)));
    global_coords(2) = (((1 - c) * r0 + (1 + c) * r1) * tan((a * M_PI) / 4.)) /
                       (2. * sqrt(1 + pow(tan((a * M_PI) / 4.), 2) +
                                  pow(tan((b * M_PI) / 4.), 2)));
    break;

  case PatchPiece::minus_x:
    global_coords(0) =
        -0.5 * ((1 - c) * r0 + (1 + c) * r1) /
        sqrt(1 + pow(tan((a * M_PI) / 4.), 2) + pow(tan((b * M_PI) / 4.), 2));
    global_coords(1) =
        -0.5 * (((1 - c) * r0 + (1 + c) * r1) * tan((b * M_PI) / 4.)) /
        sqrt(1 + pow(tan((a * M_PI) / 4.), 2) + pow(tan((b * M_PI) / 4.), 2));
    global_coords(2) = (((1 - c) * r0 + (1 + c) * r1) * tan((a * M_PI) / 4.)) /
                       (2. * sqrt(1 + pow(tan((a * M_PI) / 4.), 2) +
                                  pow(tan((b * M_PI) / 4.), 2)));
    break;

  case PatchPiece::minus_y:
    global_coords(0) = (((1 - c) * r0 + (1 + c) * r1) * tan((b * M_PI) / 4.)) /
                       (2. * sqrt(1 + pow(tan((a * M_PI) / 4.), 2) +
                                  pow(tan((b * M_PI) / 4.), 2)));
    global_coords(1) =
        -0.5 * ((1 - c) * r0 + (1 + c) * r1) /
        sqrt(1 + pow(tan((a * M_PI) / 4.), 2) + pow(tan((b * M_PI) / 4.), 2));
    global_coords(2) = (((1 - c) * r0 + (1 + c) * r1) * tan((a * M_PI) / 4.)) /
                       (2. * sqrt(1 + pow(tan((a * M_PI) / 4.), 2) +
                                  pow(tan((b * M_PI) / 4.), 2)));
    break;

  case PatchPiece::plus_z:
    global_coords(0) =
        -0.5 * (((1 - c) * r0 + (1 + c) * r1) * tan((a * M_PI) / 4.)) /
        sqrt(1 + pow(tan((a * M_PI) / 4.), 2) + pow(tan((b * M_PI) / 4.), 2));
    global_coords(1) = (((1 - c) * r0 + (1 + c) * r1) * tan((b * M_PI) / 4.)) /
                       (2. * sqrt(1 + pow(tan((a * M_PI) / 4.), 2) +
                                  pow(tan((b * M_PI) / 4.), 2)));
    global_coords(2) = ((1 - c) * r0 + (1 + c) * r1) /
                       (2. * sqrt(1 + pow(tan((a * M_PI) / 4.), 2) +
                                  pow(tan((b * M_PI) / 4.), 2)));
    break;

  case PatchPiece::minus_z:
    global_coords(0) = (((1 - c) * r0 + (1 + c) * r1) * tan((a * M_PI) / 4.)) /
                       (2. * sqrt(1 + pow(tan((a * M_PI) / 4.), 2) +
                                  pow(tan((b * M_PI) / 4.), 2)));
    global_coords(1) = (((1 - c) * r0 + (1 + c) * r1) * tan((b * M_PI) / 4.)) /
                       (2. * sqrt(1 + pow(tan((a * M_PI) / 4.), 2) +
                                  pow(tan((b * M_PI) / 4.), 2)));
    global_coords(2) =
        -0.5 * ((1 - c) * r0 + (1 + c) * r1) /
        sqrt(1 + pow(tan((a * M_PI) / 4.), 2) + pow(tan((b * M_PI) / 4.), 2));
    break;

  default:
#if !defined(__CUDACC__) && !defined(__HIP_PLATFORM_AMD__) &&                  \
    !defined(__HIP_PLATFORM_HCC__) && !defined(__INTEL_LLVM_COMPILER)
    CCTK_VERROR("Unable to compute local2global: Unknown patch piece");
#else
    assert(false);
#endif
    break;
  }

  return global_coords;
}

static inline CCTK_HOST CCTK_DEVICE auto
thornburg06_jacs(const PatchParams &par, int patch, const svec_t &global_coords)
    -> std_tuple<jac_t, djac_t> {
  using std::pow;
  using std::sqrt;

  assert(0 <= patch && patch <= (static_cast<int>(PatchPiece::unknown) - 1));

  jac_t J{};
  djac_t dJ{};

  const auto r0{par.inner_boundary};
  const auto r1{par.outer_boundary};

  const auto x{global_coords(0)};
  const auto y{global_coords(1)};
  const auto z{global_coords(2)};

  switch (static_cast<PatchPiece>(patch)) {

  case PatchPiece::plus_x:
    J(0)(0) = (-4 * z) / (M_PI * pow(x, 2) + M_PI * pow(z, 2));
    J(0)(1) = 0;
    J(0)(2) = (4 * x) / (M_PI * pow(x, 2) + M_PI * pow(z, 2));
    J(1)(0) = (-4 * y) / (M_PI * pow(x, 2) + M_PI * pow(y, 2));
    J(1)(1) = (4 * x) / (M_PI * pow(x, 2) + M_PI * pow(y, 2));
    J(1)(2) = 0;
    J(2)(0) = (-2 * x) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)(1) = (-2 * y) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)(2) = (-2 * z) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));

    dJ(0)(0, 0) = (8 * x * z) / (M_PI * pow(pow(x, 2) + pow(z, 2), 2));
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) =
        (-4 * (x - z) * (x + z)) / (M_PI * pow(pow(x, 2) + pow(z, 2), 2));
    dJ(0)(1, 1) = 0;
    dJ(0)(1, 2) = 0;
    dJ(0)(2, 2) = (-8 * x * z) / (M_PI * pow(pow(x, 2) + pow(z, 2), 2));
    dJ(1)(0, 0) = (8 * x * y) / (M_PI * pow(pow(x, 2) + pow(y, 2), 2));
    dJ(1)(0, 1) =
        (-4 * (x - y) * (x + y)) / (M_PI * pow(pow(x, 2) + pow(y, 2), 2));
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 1) = (-8 * x * y) / (M_PI * pow(pow(x, 2) + pow(y, 2), 2));
    dJ(1)(1, 2) = 0;
    dJ(1)(2, 2) = 0;
    dJ(2)(0, 0) = (-2 * (pow(y, 2) + pow(z, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(0, 1) =
        (2 * x * y) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(0, 2) =
        (2 * x * z) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(1, 1) = (-2 * (pow(x, 2) + pow(z, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(1, 2) =
        (2 * y * z) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(2, 2) = (-2 * (pow(x, 2) + pow(y, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    break;

  case PatchPiece::plus_y:
    J(0)(0) = 0;
    J(0)(1) = (-4 * z) / (M_PI * pow(y, 2) + M_PI * pow(z, 2));
    J(0)(2) = (4 * y) / (M_PI * pow(y, 2) + M_PI * pow(z, 2));
    J(1)(0) = (-4 * y) / (M_PI * pow(x, 2) + M_PI * pow(y, 2));
    J(1)(1) = (4 * x) / (M_PI * pow(x, 2) + M_PI * pow(y, 2));
    J(1)(2) = 0;
    J(2)(0) = (-2 * x) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)(1) = (-2 * y) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)(2) = (-2 * z) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));

    dJ(0)(0, 0) = 0;
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) = 0;
    dJ(0)(1, 1) = (8 * y * z) / (M_PI * pow(pow(y, 2) + pow(z, 2), 2));
    dJ(0)(1, 2) =
        (-4 * (y - z) * (y + z)) / (M_PI * pow(pow(y, 2) + pow(z, 2), 2));
    dJ(0)(2, 2) = (-8 * y * z) / (M_PI * pow(pow(y, 2) + pow(z, 2), 2));
    dJ(1)(0, 0) = (8 * x * y) / (M_PI * pow(pow(x, 2) + pow(y, 2), 2));
    dJ(1)(0, 1) =
        (-4 * (x - y) * (x + y)) / (M_PI * pow(pow(x, 2) + pow(y, 2), 2));
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 1) = (-8 * x * y) / (M_PI * pow(pow(x, 2) + pow(y, 2), 2));
    dJ(1)(1, 2) = 0;
    dJ(1)(2, 2) = 0;
    dJ(2)(0, 0) = (-2 * (pow(y, 2) + pow(z, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(0, 1) =
        (2 * x * y) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(0, 2) =
        (2 * x * z) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(1, 1) = (-2 * (pow(x, 2) + pow(z, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(1, 2) =
        (2 * y * z) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(2, 2) = (-2 * (pow(x, 2) + pow(y, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    break;

  case PatchPiece::minus_x:
    J(0)(0) = (4 * z) / (M_PI * pow(x, 2) + M_PI * pow(z, 2));
    J(0)(1) = 0;
    J(0)(2) = (-4 * x) / (M_PI * pow(x, 2) + M_PI * pow(z, 2));
    J(1)(0) = (-4 * y) / (M_PI * pow(x, 2) + M_PI * pow(y, 2));
    J(1)(1) = (4 * x) / (M_PI * pow(x, 2) + M_PI * pow(y, 2));
    J(1)(2) = 0;
    J(2)(0) = (-2 * x) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)(1) = (-2 * y) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)(2) = (-2 * z) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));

    dJ(0)(0, 0) = (-8 * x * z) / (M_PI * pow(pow(x, 2) + pow(z, 2), 2));
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) =
        (4 * (x - z) * (x + z)) / (M_PI * pow(pow(x, 2) + pow(z, 2), 2));
    dJ(0)(1, 1) = 0;
    dJ(0)(1, 2) = 0;
    dJ(0)(2, 2) = (8 * x * z) / (M_PI * pow(pow(x, 2) + pow(z, 2), 2));
    dJ(1)(0, 0) = (8 * x * y) / (M_PI * pow(pow(x, 2) + pow(y, 2), 2));
    dJ(1)(0, 1) =
        (-4 * (x - y) * (x + y)) / (M_PI * pow(pow(x, 2) + pow(y, 2), 2));
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 1) = (-8 * x * y) / (M_PI * pow(pow(x, 2) + pow(y, 2), 2));
    dJ(1)(1, 2) = 0;
    dJ(1)(2, 2) = 0;
    dJ(2)(0, 0) = (-2 * (pow(y, 2) + pow(z, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(0, 1) =
        (2 * x * y) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(0, 2) =
        (2 * x * z) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(1, 1) = (-2 * (pow(x, 2) + pow(z, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(1, 2) =
        (2 * y * z) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(2, 2) = (-2 * (pow(x, 2) + pow(y, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    break;

  case PatchPiece::minus_y:
    J(0)(0) = 0;
    J(0)(1) = (4 * z) / (M_PI * pow(y, 2) + M_PI * pow(z, 2));
    J(0)(2) = (-4 * y) / (M_PI * pow(y, 2) + M_PI * pow(z, 2));
    J(1)(0) = (-4 * y) / (M_PI * pow(x, 2) + M_PI * pow(y, 2));
    J(1)(1) = (4 * x) / (M_PI * pow(x, 2) + M_PI * pow(y, 2));
    J(1)(2) = 0;
    J(2)(0) = (-2 * x) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)(1) = (-2 * y) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)(2) = (-2 * z) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));

    dJ(0)(0, 0) = 0;
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) = 0;
    dJ(0)(1, 1) = (-8 * y * z) / (M_PI * pow(pow(y, 2) + pow(z, 2), 2));
    dJ(0)(1, 2) =
        (4 * (y - z) * (y + z)) / (M_PI * pow(pow(y, 2) + pow(z, 2), 2));
    dJ(0)(2, 2) = (8 * y * z) / (M_PI * pow(pow(y, 2) + pow(z, 2), 2));
    dJ(1)(0, 0) = (8 * x * y) / (M_PI * pow(pow(x, 2) + pow(y, 2), 2));
    dJ(1)(0, 1) =
        (-4 * (x - y) * (x + y)) / (M_PI * pow(pow(x, 2) + pow(y, 2), 2));
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 1) = (-8 * x * y) / (M_PI * pow(pow(x, 2) + pow(y, 2), 2));
    dJ(1)(1, 2) = 0;
    dJ(1)(2, 2) = 0;
    dJ(2)(0, 0) = (-2 * (pow(y, 2) + pow(z, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(0, 1) =
        (2 * x * y) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(0, 2) =
        (2 * x * z) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(1, 1) = (-2 * (pow(x, 2) + pow(z, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(1, 2) =
        (2 * y * z) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(2, 2) = (-2 * (pow(x, 2) + pow(y, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    break;

  case PatchPiece::plus_z:
    J(0)(0) = (-4 * z) / (M_PI * pow(x, 2) + M_PI * pow(z, 2));
    J(0)(1) = 0;
    J(0)(2) = (4 * x) / (M_PI * pow(x, 2) + M_PI * pow(z, 2));
    J(1)(0) = 0;
    J(1)(1) = (4 * z) / (M_PI * pow(y, 2) + M_PI * pow(z, 2));
    J(1)(2) = (-4 * y) / (M_PI * pow(y, 2) + M_PI * pow(z, 2));
    J(2)(0) = (-2 * x) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)(1) = (-2 * y) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)(2) = (-2 * z) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));

    dJ(0)(0, 0) = (8 * x * z) / (M_PI * pow(pow(x, 2) + pow(z, 2), 2));
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) =
        (-4 * (x - z) * (x + z)) / (M_PI * pow(pow(x, 2) + pow(z, 2), 2));
    dJ(0)(1, 1) = 0;
    dJ(0)(1, 2) = 0;
    dJ(0)(2, 2) = (-8 * x * z) / (M_PI * pow(pow(x, 2) + pow(z, 2), 2));
    dJ(1)(0, 0) = 0;
    dJ(1)(0, 1) = 0;
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 1) = (-8 * y * z) / (M_PI * pow(pow(y, 2) + pow(z, 2), 2));
    dJ(1)(1, 2) =
        (4 * (y - z) * (y + z)) / (M_PI * pow(pow(y, 2) + pow(z, 2), 2));
    dJ(1)(2, 2) = (8 * y * z) / (M_PI * pow(pow(y, 2) + pow(z, 2), 2));
    dJ(2)(0, 0) = (-2 * (pow(y, 2) + pow(z, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(0, 1) =
        (2 * x * y) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(0, 2) =
        (2 * x * z) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(1, 1) = (-2 * (pow(x, 2) + pow(z, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(1, 2) =
        (2 * y * z) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(2, 2) = (-2 * (pow(x, 2) + pow(y, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    break;

  case PatchPiece::minus_z:
    J(0)(0) = (-4 * z) / (M_PI * pow(x, 2) + M_PI * pow(z, 2));
    J(0)(1) = 0;
    J(0)(2) = (4 * x) / (M_PI * pow(x, 2) + M_PI * pow(z, 2));
    J(1)(0) = 0;
    J(1)(1) = (-4 * z) / (M_PI * pow(y, 2) + M_PI * pow(z, 2));
    J(1)(2) = (4 * y) / (M_PI * pow(y, 2) + M_PI * pow(z, 2));
    J(2)(0) = (-2 * x) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)(1) = (-2 * y) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)(2) = (-2 * z) / ((r0 - r1) * sqrt(pow(x, 2) + pow(y, 2) + pow(z, 2)));

    dJ(0)(0, 0) = (8 * x * z) / (M_PI * pow(pow(x, 2) + pow(z, 2), 2));
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) =
        (-4 * (x - z) * (x + z)) / (M_PI * pow(pow(x, 2) + pow(z, 2), 2));
    dJ(0)(1, 1) = 0;
    dJ(0)(1, 2) = 0;
    dJ(0)(2, 2) = (-8 * x * z) / (M_PI * pow(pow(x, 2) + pow(z, 2), 2));
    dJ(1)(0, 0) = 0;
    dJ(1)(0, 1) = 0;
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 1) = (8 * y * z) / (M_PI * pow(pow(y, 2) + pow(z, 2), 2));
    dJ(1)(1, 2) =
        (-4 * (y - z) * (y + z)) / (M_PI * pow(pow(y, 2) + pow(z, 2), 2));
    dJ(1)(2, 2) = (-8 * y * z) / (M_PI * pow(pow(y, 2) + pow(z, 2), 2));
    dJ(2)(0, 0) = (-2 * (pow(y, 2) + pow(z, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(0, 1) =
        (2 * x * y) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(0, 2) =
        (2 * x * z) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(1, 1) = (-2 * (pow(x, 2) + pow(z, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(1, 2) =
        (2 * y * z) / ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    dJ(2)(2, 2) = (-2 * (pow(x, 2) + pow(y, 2))) /
                  ((r0 - r1) * pow(pow(x, 2) + pow(y, 2) + pow(z, 2), 1.5));
    break;

  default:
#if !defined(__CUDACC__) && !defined(__HIP_PLATFORM_AMD__) &&                  \
    !defined(__HIP_PLATFORM_HCC__) && !defined(__INTEL_LLVM_COMPILER)
    CCTK_VERROR("Unable to compute jacobians: Unknown patch piece");
#else
    assert(false);
#endif
    break;
  }

  return std_make_tuple(J, dJ);
}

CCTK_HOST CCTK_DEVICE auto dlocal_dglobal(const PatchParams &par, int patch,
                                          const svec_t &local_coords)
    -> std_tuple<svec_t, jac_t> {
  const auto data{d2local_dglobal2(par, patch, local_coords)};
  return std_make_tuple(std::get<0>(data), std::get<1>(data));
}

CCTK_HOST CCTK_DEVICE auto d2local_dglobal2(const PatchParams &par, int patch,
                                            const svec_t &local_coords)
    -> std_tuple<svec_t, jac_t, djac_t> {
  const auto local_to_global_result{local2global(par, patch, local_coords)};
  const auto jacobian_results{
      thornburg06_jacs(par, patch, local_to_global_result)};

  return std_make_tuple(local_to_global_result, std::get<0>(jacobian_results),
                        std::get<1>(jacobian_results));
}

static inline auto make_patch(const PatchPiece &p, const PatchParams &par)
    -> Patch {

  const auto twice_overlap = 2 * par.patch_overlap;
  const CCTK_REAL angular_delta = 2.0 / par.angular_cells;

  Patch patch{};

  // Angular faces are interpatch — overlap is needed so the ghost zone has
  // source cells for the interpolation.  Radial faces are outer boundaries
  // (both inner and outer), so no radial overlap is needed or wanted.
  patch.ncells = {par.angular_cells + twice_overlap,
                  par.angular_cells + twice_overlap, par.radial_cells};

  patch.xmin = {
      CCTK_REAL{-1.0} - par.patch_overlap * angular_delta,
      CCTK_REAL{-1.0} - par.patch_overlap * angular_delta,
      CCTK_REAL{-1.0},
  };

  patch.xmax = {
      CCTK_REAL{1.0} + par.patch_overlap * angular_delta,
      CCTK_REAL{1.0} + par.patch_overlap * angular_delta,
      CCTK_REAL{1.0},
  };

  patch.is_cartesian = false;
  patch.c_is_radial = true;

  PatchFace ob{true, -1};
  PatchFace px{false, static_cast<int>(PatchPiece::plus_x)};
  PatchFace mx{false, static_cast<int>(PatchPiece::minus_x)};
  PatchFace py{false, static_cast<int>(PatchPiece::plus_y)};
  PatchFace my{false, static_cast<int>(PatchPiece::minus_y)};
  PatchFace pz{false, static_cast<int>(PatchPiece::plus_z)};
  PatchFace mz{false, static_cast<int>(PatchPiece::minus_z)};

  switch (p) {

  case PatchPiece::plus_x:
    patch.name = "Plus X";
    patch.faces = {{mz, my, ob}, {pz, py, ob}};
    break;

  case PatchPiece::minus_x:
    patch.name = "Minus X";
    patch.faces = {{mz, py, ob}, {pz, my, ob}};
    break;

  case PatchPiece::plus_y:
    patch.name = "Plus Y";
    patch.faces = {{mz, px, ob}, {pz, mx, ob}};
    break;

  case PatchPiece::minus_y:
    patch.name = "Minus Y";
    patch.faces = {{mz, mx, ob}, {pz, px, ob}};
    break;

  case PatchPiece::plus_z:
    patch.name = "Plus Z";
    patch.faces = {{px, my, ob}, {mx, py, ob}};
    break;

  case PatchPiece::minus_z:
    patch.name = "Minus Z";
    patch.faces = {{mx, my, ob}, {px, py, ob}};
    break;

  default:
#if !defined(__CUDACC__) && !defined(__HIP_PLATFORM_AMD__) &&                  \
    !defined(__HIP_PLATFORM_HCC__) && !defined(__INTEL_LLVM_COMPILER)
    CCTK_VERROR("Unable to create patch. Unknown patch piece");
#else
    assert(false);
#endif
    break;
  }

  return patch;
}

auto make_system(const PatchParams &par) -> PatchSystem {
  return PatchSystem{.name = "Thornburg06",
                     .id_tag = PatchSystems::thornburg06,
                     .patches = {make_patch(PatchPiece::plus_x, par),
                                 make_patch(PatchPiece::minus_x, par),
                                 make_patch(PatchPiece::plus_y, par),
                                 make_patch(PatchPiece::minus_y, par),
                                 make_patch(PatchPiece::plus_z, par),
                                 make_patch(PatchPiece::minus_z, par)}};
}

auto unit_test(std::size_t repetitions, std::size_t seed,
               const PatchParams &par) -> bool {
  using UnitTests::near;

  UnitTests::engine_t engine{
      static_cast<UnitTests::engine_t::result_type>(seed)};

  const auto r0{par.inner_boundary};
  const auto r1{par.outer_boundary};
  const int npatches{static_cast<int>(PatchPiece::unknown)};

  PatchParams nominal_par{par};
  nominal_par.patch_overlap = 0;
  const auto nominal{make_system(nominal_par)};
  const auto boxes{UnitTests::sampling_boxes(nominal, make_system(par))};

  const auto l2g{
      [&](int p, const svec_t &l) { return local2global(par, p, l); }};
  const auto g2l{[&](const svec_t &g) { return global2local(par, g); }};
  const auto d2{
      [&](int p, const svec_t &l) { return d2local_dglobal2(par, p, l); }};

  std::vector<int> shells{};
  for (int p = 0; p < npatches; ++p) {
    shells.push_back(p);
  }

  bool all_pass{true};

  all_pass =
      UnitTests::check_spacing("Thornburg06", nominal, make_system(par)) &&
      all_pass;

  {
    std::uniform_real_distribution<CCTK_REAL> r_dist{r0, r1};
    const auto sample_global{[&]() {
      const CCTK_REAL r{r_dist(engine)};
      const svec_t dir{UnitTests::random_direction(engine)};
      return svec_t{r * dir(0), r * dir(1), r * dir(2)};
    }};
    all_pass = UnitTests::check_global_roundtrips(
                   "Thornburg06", repetitions, r1, sample_global, l2g, g2l) &&
               all_pass;
  }

  // Points in the hole r < r0 are not rejected: global2local hands them to the
  // patch of the dominant axis with a radial local coordinate below -1.
  {
    std::uniform_real_distribution<CCTK_REAL> r_dist{CCTK_REAL{0.01} * r0, r0};
    for (std::size_t rep = 0; rep < repetitions; ++rep) {
      const CCTK_REAL r{r_dist(engine)};
      const svec_t dir{UnitTests::random_direction(engine)};
      const svec_t g{r * dir(0), r * dir(1), r * dir(2)};
      const auto l{global2local(par, g)};
      const int q{std::get<0>(l)};
      const svec_t lq{std::get<1>(l)};
      const bool passed{0 <= q && q < npatches && lq(2) < -1 &&
                        near(local2global(par, q, lq), g, r1)};
      if (!passed) {
        CCTK_VINFO("Thornburg06: inner-hole check \033[1;31mFAILED\033[0m. "
                   "Global (%.16f, %.16f, %.16f) -> patch %i local (%.16f, "
                   "%.16f, %.16f)",
                   g(0), g(1), g(2), q, lq(0), lq(1), lq(2));
        all_pass = false;
      }
    }
  }

  all_pass =
      UnitTests::check_local_roundtrips("Thornburg06", nominal, boxes,
                                        repetitions, engine, r1, l2g, g2l) &&
      all_pass;

  {
    const svec_t global_coords{r0 + (r1 - r0) / CCTK_REAL{2.0}, CCTK_REAL{0.0},
                               CCTK_REAL{0.0}};
    const auto owner{get_owner_patch(par, global_coords)};

    if (owner != PatchPiece::plus_x) {
      CCTK_VINFO("Thornburg06: patch owner test \033[1;31mFAILED\033[0m. "
                 "Expected owner patch %i but got patch %i",
                 static_cast<int>(PatchPiece::plus_x), static_cast<int>(owner));
      all_pass = false;
    }
  }

  const auto axis{[](int q) { return UnitTests::shell_axis(q, 0); }};
  const auto expected{
      [&](const svec_t &n, const svec_t &A, const svec_t &B, const svec_t &l) {
        return UnitTests::equiangular_shell_point(n, A, B, l, r0, r1);
      }};
  all_pass = UnitTests::check_shell_map("Thornburg06", nominal, shells, boxes,
                                        repetitions, engine, r1, l2g, axis,
                                        expected) &&
             all_pass;

  all_pass = UnitTests::check_equiangular("Thornburg06", shells, boxes,
                                          repetitions, engine, r1, l2g) &&
             all_pass;

  // The local c spans [r0, r1], so a fixed step in c is too coarse near r0 on
  // wide shells; scale the radial step with the radius instead.
  const auto sample_local{
      [&](int p) { return UnitTests::sample(engine, boxes.at(p)); }};
  const auto step_size{[&](int, const svec_t &, const svec_t &g0, int m) {
    return m == 2 ? 2 * UnitTests::norm(g0) / (r1 - r0) : CCTK_REAL{1};
  }};
  all_pass = UnitTests::check_jacobians("Thornburg06", npatches, repetitions,
                                        r1, l2g, d2, sample_local, step_size) &&
             all_pass;

  return all_pass;
}

} // namespace CapyrX::MultiPatch::Thornburg06
