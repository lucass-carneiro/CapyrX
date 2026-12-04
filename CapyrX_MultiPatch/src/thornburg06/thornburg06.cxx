#include "thornburg06.hxx"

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

template <typename fp_type>
static inline auto isapprox(fp_type x, fp_type y, fp_type atol = 0.0) -> bool {
  using std::abs;
  using std::max;
  using std::sqrt;

  const fp_type rtol{
      atol > 0.0 ? 0.0 : sqrt(std::numeric_limits<fp_type>::epsilon())};
  return abs(x - y) <= max(atol, rtol * max(abs(x), abs(y)));
}

auto unit_test(std::size_t repetitions, std::size_t seed,
               const PatchParams &par) -> bool {
  using std::cos;
  using std::sin;

  using real_dist = std::uniform_real_distribution<CCTK_REAL>;
  using int_dist = std::uniform_int_distribution<CCTK_INT>;

  std::mt19937 engine{static_cast<unsigned long>(seed)};

  real_dist r_dist{0.0, par.outer_boundary};
  real_dist theta_dist{0.0, M_PI};
  real_dist phi_dist{0.0, 2.0 * M_PI};

  real_dist local_dist{-1.0, 1.0};
  int_dist patch_dist{0, static_cast<CCTK_INT>(PatchPiece::unknown) - 1};

  bool all_pass{true};

  // local2global(global2local(global)) == global ?
  for (CCTK_INT i = 0; i < repetitions; i++) {
    const auto r{r_dist(engine)};
    const auto theta{theta_dist(engine)};
    const auto phi{phi_dist(engine)};

    const auto x{r * sin(theta) * cos(phi)};
    const auto y{r * sin(theta) * sin(phi)};
    const auto z{r * cos(theta)};

    const svec_t g_i{x, y, z};

    const auto l{global2local(par, g_i)};
    const auto g_f{local2global(par, std::get<0>(l), std::get<1>(l))};

    const auto passed{isapprox(g_i(0), g_f(0)) && isapprox(g_i(1), g_f(1)) &&
                      isapprox(g_i(2), g_f(2))};

    if (!passed) {
      CCTK_VINFO("local2global(global2local(global)) == global repetition %i "
                 "\033[1;31mFAILED\033[0m. Expected (%.16f, %.16f, %.16f) "
                 "but got (%.16f, %.16f, %.16f)",
                 i, g_i(0), g_i(1), g_i(2), g_f(0), g_f(1), g_f(2));
      all_pass = false;
    }
  }

  // global2local(local2global(local)) == global ?
  for (CCTK_INT i = 0; i < repetitions; i++) {
    const int p_i{patch_dist(engine)};
    const svec_t l_i{local_dist(engine), local_dist(engine),
                     local_dist(engine)};

    const auto g{local2global(par, p_i, l_i)};
    const auto l{global2local(par, g)};

    const auto &p_f{std::get<0>(l)};
    const auto &l_f{std::get<1>(l)};

    const auto passed{isapprox(l_i(0), l_f(0)) && isapprox(l_i(1), l_f(1)) &&
                      isapprox(l_i(2), l_f(2)) && p_i == p_f};

    if (!passed) {
      CCTK_VINFO(
          "global2local(local2global(local)) == global repetition %i "
          "\033[1;31mFAILED\033[0m. Expected (%.16f, %.16f, %.16f) patch %i "
          "but got (%.16f, %.16f, %.16f) patch %i",
          i, l_i(0), l_i(1), l_i(2), p_i, l_f(0), l_f(1), l_f(2), p_f);
      all_pass = false;
    }
  }

  // Patch owner
  {
    const svec_t global_coords{par.inner_boundary +
                                   (par.outer_boundary - par.inner_boundary) /
                                       CCTK_REAL{2.0},
                               CCTK_REAL{0.0}, CCTK_REAL{0.0}};
    const auto owner{get_owner_patch(par, global_coords)};

    if (owner != PatchPiece::plus_x) {
      CCTK_VINFO(
          "Patch owner test failed. Expected owner patch %i but got patch %i",
          static_cast<int>(PatchPiece::plus_x), static_cast<int>(owner));
      all_pass = false;
    }
  }

  // Check the analytic J and dJ against central differences of local2global
  // with J.M = I and dJ(i)(j,k).M(k,m) = dJ(i)(j)/dlocal_m, where
  // M(k,m) = dglobal_k/dlocal_m. Samples cover the overlap band, which
  // interpatch interpolation reads.
  {
    using std::abs;
    using std::max;
    using std::pow;
    using std::sqrt;

    const CCTK_REAL eps{std::numeric_limits<CCTK_REAL>::epsilon()};
    const CCTK_REAL h{pow(eps, CCTK_REAL{1} / 3)};
    const CCTK_REAL tol{CCTK_REAL{1000} * pow(eps, CCTK_REAL{2} / 3)};

    const auto close{[&](CCTK_REAL x, CCTK_REAL y) {
      return abs(x - y) <= tol + tol * max(abs(x), abs(y));
    }};

    const CCTK_REAL angular_extent{
        CCTK_REAL{1} + CCTK_REAL{2} * par.patch_overlap / par.angular_cells};
    real_dist angular_dist{-angular_extent, angular_extent};
    real_dist radial_dist{-1.0, 1.0};
    std::size_t jac_checks{0};

    for (int p = 0; p <= static_cast<int>(PatchPiece::unknown) - 1; ++p) {
      for (CCTK_INT rep = 0; rep < repetitions; ++rep) {
        const svec_t l0{angular_dist(engine), angular_dist(engine),
                        radial_dist(engine)};

        const auto base{d2local_dglobal2(par, p, l0)};
        const auto &J0{std::get<1>(base)};
        const auto &dJ0{std::get<2>(base)};

        // The local c spans [r0, r1], so a fixed step in c is too coarse near
        // r0 on wide shells; scale the radial step with the radius instead.
        const auto &g0{std::get<0>(base)};
        const CCTK_REAL radial_scale{
            2 * sqrt(g0(0) * g0(0) + g0(1) * g0(1) + g0(2) * g0(2)) /
            (par.outer_boundary - par.inner_boundary)};

        ++jac_checks;

        for (int m = 0; m < 3; ++m) {
          // Use the represented step so the rounding of l0 +/- step cancels.
          const CCTK_REAL step{m == 2 ? h * radial_scale : h};
          svec_t lp{l0}, lm{l0};
          lp(m) += step;
          lm(m) -= step;
          const CCTK_REAL two_h{lp(m) - lm(m)};

          const auto base_p{d2local_dglobal2(par, p, lp)};
          const auto base_m{d2local_dglobal2(par, p, lm)};
          const auto &gp{std::get<0>(base_p)};
          const auto &gm{std::get<0>(base_m)};
          const auto &Jp{std::get<1>(base_p)};
          const auto &Jm{std::get<1>(base_m)};

          CCTK_REAL M[3];
          for (int k = 0; k < 3; ++k) {
            M[k] = (gp(k) - gm(k)) / two_h;
          }

          for (int i = 0; i < 3; ++i) {
            CCTK_REAL jm{0};
            for (int k = 0; k < 3; ++k) {
              jm += J0(i)(k) * M[k];
            }
            const CCTK_REAL expected{i == m ? CCTK_REAL{1} : CCTK_REAL{0}};
            if (!close(jm, expected)) {
              CCTK_VINFO("Jacobian J.M = I check \033[1;31mFAILED\033[0m on "
                         "patch %i, local (%.16f, %.16f, %.16f), entry "
                         "(%i,%i): got %.16e, expected %.16e",
                         p, l0(0), l0(1), l0(2), i, m, jm, expected);
              all_pass = false;
            }
          }

          for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
              const CCTK_REAL fd{(Jp(i)(j) - Jm(i)(j)) / two_h};
              CCTK_REAL analytic{0};
              for (int k = 0; k < 3; ++k) {
                analytic += dJ0(i)(j, k) * M[k];
              }
              if (!close(fd, analytic)) {
                CCTK_VINFO("Jacobian derivative dJ check \033[1;31mFAILED"
                           "\033[0m on patch %i, local (%.16f, %.16f, %.16f), "
                           "entry (%i,%i,%i): FD %.16e, analytic %.16e",
                           p, l0(0), l0(1), l0(2), i, j, m, fd, analytic);
                all_pass = false;
              }
            }
          }
        }
      }
    }

    if (jac_checks == 0) {
      CCTK_VINFO("Jacobian FD check exercised no samples "
                 "\033[1;31m(vacuous)\033[0m. Increase repetitions.");
      all_pass = false;
    }
  }

  return all_pass;
}

} // namespace CapyrX::MultiPatch::Thornburg06