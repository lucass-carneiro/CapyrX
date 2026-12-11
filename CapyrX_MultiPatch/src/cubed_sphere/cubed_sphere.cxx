#include "cubed_sphere.hxx"
#include "unit_tests.hxx"

#include <cmath>
#include <random>

namespace CapyrX::MultiPatch::CubedSphere {

enum class PatchPiece : int {
  cartesian = 0,

  plus_x = 1,
  minus_x = 2,

  plus_y = 3,
  minus_y = 4,

  plus_z = 5,
  minus_z = 6,

  unknown = 7
};

static inline CCTK_HOST CCTK_DEVICE auto
get_owner_patch(const PatchParams &par,
                const svec_t &global_coords) -> PatchPiece {
  using std::distance;
  using std::fabs;
  using std::max_element;

  const auto x{global_coords(0)};
  const auto y{global_coords(1)};
  const auto z{global_coords(2)};

  const auto abs_x{fabs(x)};
  const auto abs_y{fabs(y)};
  const auto abs_z{fabs(z)};

  const auto r0{par.inner_boundary};

  if (abs_x <= r0 && abs_y <= r0 && abs_z <= r0) {
    return PatchPiece::cartesian;
  }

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

CCTK_HOST CCTK_DEVICE auto
global2local(const PatchParams &par,
             const svec_t &global_coords) -> std_tuple<int, svec_t> {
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

  case PatchPiece::cartesian:
    local_coords(0) = x;
    local_coords(1) = y;
    local_coords(2) = z;
    break;

  case PatchPiece::plus_x:
    local_coords(0) = z / x;
    local_coords(1) = y / x;
    local_coords(2) =
        (pow(r0, 2) - pow(r1, 2) + pow(y, 2) + pow(z, 2) +
         sqrt(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
              4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
              4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)))) /
        pow(r0 - r1, 2);
    break;

  case PatchPiece::plus_y:
    local_coords(0) = z / y;
    local_coords(1) = -(x / y);
    local_coords(2) =
        (pow(r0, 2) - pow(r1, 2) + pow(x, 2) + pow(z, 2) +
         sqrt(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
              4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
              4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)))) /
        pow(r0 - r1, 2);
    break;

  case PatchPiece::minus_x:
    local_coords(0) = -(z / x);
    local_coords(1) = y / x;
    local_coords(2) =
        (pow(r0, 2) - pow(r1, 2) + pow(y, 2) + pow(z, 2) +
         sqrt(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
              4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
              4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)))) /
        pow(r0 - r1, 2);
    break;

  case PatchPiece::minus_y:
    local_coords(0) = -(z / y);
    local_coords(1) = -(x / y);
    local_coords(2) =
        (pow(r0, 2) - pow(r1, 2) + pow(x, 2) + pow(z, 2) +
         sqrt(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
              4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
              4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)))) /
        pow(r0 - r1, 2);
    break;

  case PatchPiece::plus_z:
    local_coords(0) = -(x / z);
    local_coords(1) = y / z;
    local_coords(2) = (pow(r0, 2) - pow(r1, 2) + pow(x, 2) + pow(y, 2) +
                       sqrt((pow(x, 2) + pow(y, 2)) *
                                (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                            4 * pow(r0 - r1, 2) * pow(z, 2))) /
                      pow(r0 - r1, 2);
    break;

  case PatchPiece::minus_z:
    local_coords(0) = -(x / z);
    local_coords(1) = -(y / z);
    local_coords(2) = (pow(r0, 2) - pow(r1, 2) + pow(x, 2) + pow(y, 2) +
                       sqrt((pow(x, 2) + pow(y, 2)) *
                                (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                            4 * pow(r0 - r1, 2) * pow(z, 2))) /
                      pow(r0 - r1, 2);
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

  assert(0 <= patch && patch <= (static_cast<int>(PatchPiece::unknown) - 1));

  const auto r0{par.inner_boundary};
  const auto r1{par.outer_boundary};

  const auto a{local_coords(0)};
  const auto b{local_coords(1)};
  const auto c{local_coords(2)};

  svec_t global_coords = {0.0, 0.0, 0.0};

  switch (static_cast<PatchPiece>(patch)) {

  case PatchPiece::cartesian:
    global_coords(0) = a;
    global_coords(1) = b;
    global_coords(2) = c;
    break;

  case PatchPiece::plus_x:
    global_coords(0) =
        (r0 - c * r0 + r1 + c * r1) /
        (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c)));
    global_coords(1) =
        (b * (r0 - c * r0 + r1 + c * r1)) /
        (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c)));
    global_coords(2) =
        (a * (r0 - c * r0 + r1 + c * r1)) /
        (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c)));
    break;

  case PatchPiece::plus_y:
    global_coords(0) =
        -((b * (r0 - c * r0 + r1 + c * r1)) /
          (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c))));
    global_coords(1) =
        (r0 - c * r0 + r1 + c * r1) /
        (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c)));
    global_coords(2) =
        (a * (r0 - c * r0 + r1 + c * r1)) /
        (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c)));
    break;

  case PatchPiece::minus_x:
    global_coords(0) =
        -((r0 - c * r0 + r1 + c * r1) /
          (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c))));
    global_coords(1) =
        -((b * (r0 - c * r0 + r1 + c * r1)) /
          (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c))));
    global_coords(2) =
        (a * (r0 - c * r0 + r1 + c * r1)) /
        (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c)));
    break;

  case PatchPiece::minus_y:
    global_coords(0) =
        (b * (r0 - c * r0 + r1 + c * r1)) /
        (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c)));
    global_coords(1) =
        -((r0 - c * r0 + r1 + c * r1) /
          (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c))));
    global_coords(2) =
        (a * (r0 - c * r0 + r1 + c * r1)) /
        (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c)));
    break;

  case PatchPiece::plus_z:
    global_coords(0) =
        -((a * (r0 - c * r0 + r1 + c * r1)) /
          (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c))));
    global_coords(1) =
        (b * (r0 - c * r0 + r1 + c * r1)) /
        (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c)));
    global_coords(2) =
        (r0 - c * r0 + r1 + c * r1) /
        (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c)));
    break;

  case PatchPiece::minus_z:
    global_coords(0) =
        (a * (r0 - c * r0 + r1 + c * r1)) /
        (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c)));
    global_coords(1) =
        (b * (r0 - c * r0 + r1 + c * r1)) /
        (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c)));
    global_coords(2) =
        -((r0 - c * r0 + r1 + c * r1) /
          (sqrt(2) * sqrt(2 + pow(a, 2) * (1 + c) + pow(b, 2) * (1 + c))));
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
cubed_sphere_jacs(const PatchParams &par, int patch,
                  const svec_t &global_coords) -> std_tuple<jac_t, djac_t> {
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

  case PatchPiece::cartesian:
    J(0)(0) = 1;
    J(0)(1) = 0;
    J(0)(2) = 0;
    J(1)(0) = 0;
    J(1)(1) = 1;
    J(1)(2) = 0;
    J(2)(0) = 0;
    J(2)(1) = 0;
    J(2)(2) = 1;

    dJ(0)(0, 0) = 0;
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) = 0;
    dJ(0)(1, 0) = 0;
    dJ(0)(1, 1) = 0;
    dJ(0)(1, 2) = 0;
    dJ(0)(2, 0) = 0;
    dJ(0)(2, 1) = 0;
    dJ(0)(2, 2) = 0;
    dJ(1)(0, 0) = 0;
    dJ(1)(0, 1) = 0;
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 0) = 0;
    dJ(1)(1, 1) = 0;
    dJ(1)(1, 2) = 0;
    dJ(1)(2, 0) = 0;
    dJ(1)(2, 1) = 0;
    dJ(1)(2, 2) = 0;
    dJ(2)(0, 0) = 0;
    dJ(2)(0, 1) = 0;
    dJ(2)(0, 2) = 0;
    dJ(2)(1, 0) = 0;
    dJ(2)(1, 1) = 0;
    dJ(2)(1, 2) = 0;
    dJ(2)(2, 0) = 0;
    dJ(2)(2, 1) = 0;
    dJ(2)(2, 2) = 0;
    break;

  case PatchPiece::plus_x:
    J(0)(0) = -(z / pow(x, 2));
    J(0)(1) = 0;
    J(0)(2) = 1 / x;
    J(1)(0) = -(y / pow(x, 2));
    J(1)(1) = 1 / x;
    J(1)(2) = 0;
    J(2)
    (0) = (4 * x) /
          sqrt(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
               4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
               4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)
    (1) =
        (2 * y *
         (1 +
          (2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2)) /
              sqrt(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                   4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                   4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2))))) /
        pow(r0 - r1, 2);
    J(2)
    (2) =
        (2 * z *
         (1 +
          (2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2)) /
              sqrt(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                   4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                   4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2))))) /
        pow(r0 - r1, 2);

    dJ(0)(0, 0) = (2 * z) / pow(x, 3);
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) = -pow(x, -2);
    dJ(0)(1, 0) = 0;
    dJ(0)(1, 1) = 0;
    dJ(0)(1, 2) = 0;
    dJ(0)(2, 0) = -pow(x, -2);
    dJ(0)(2, 1) = 0;
    dJ(0)(2, 2) = 0;
    dJ(1)(0, 0) = (2 * y) / pow(x, 3);
    dJ(1)(0, 1) = -pow(x, -2);
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 0) = -pow(x, -2);
    dJ(1)(1, 1) = 0;
    dJ(1)(1, 2) = 0;
    dJ(1)(2, 0) = 0;
    dJ(1)(2, 1) = 0;
    dJ(1)(2, 2) = 0;
    dJ(2)(0, 0) =
        (4 * (pow(y, 2) + pow(z, 2)) *
         (4 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(0, 1) =
        (-8 * x * y * (2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(0, 2) =
        (-8 * x * z * (2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(1, 0) =
        (-8 * x * y * (2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(1, 1) =
        (2 -
         (4 * pow(y, 2) * pow(2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2), 2)) /
             pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                     4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                     4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
                 1.5) +
         (2 * (2 * r0 * (r0 - r1) + 3 * pow(y, 2) + pow(z, 2))) /
             sqrt(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                  4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                  4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)))) /
        pow(r0 - r1, 2);
    dJ(2)(1, 2) =
        (16 * (-pow(r0, 2) + pow(x, 2)) * y * z) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(2, 0) =
        (-8 * x * z * (2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(2, 1) =
        (16 * (-pow(r0, 2) + pow(x, 2)) * y * z) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(2, 2) =
        (2 -
         (4 * pow(z, 2) * pow(2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2), 2)) /
             pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                     4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                     4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
                 1.5) +
         (2 * (2 * r0 * (r0 - r1) + pow(y, 2) + 3 * pow(z, 2))) /
             sqrt(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                  4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                  4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)))) /
        pow(r0 - r1, 2);
    break;

  case PatchPiece::plus_y:
    J(0)(0) = 0;
    J(0)(1) = -(z / pow(y, 2));
    J(0)(2) = 1 / y;
    J(1)(0) = -(1 / y);
    J(1)(1) = x / pow(y, 2);
    J(1)(2) = 0;
    J(2)
    (0) =
        (2 * x *
         (1 +
          (2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2)) /
              sqrt(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                   4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                   4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2))))) /
        pow(r0 - r1, 2);
    J(2)
    (1) = (4 * y) /
          sqrt(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
               4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
               4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)));
    J(2)
    (2) =
        (2 * z *
         (1 +
          (2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2)) /
              sqrt(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                   4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                   4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2))))) /
        pow(r0 - r1, 2);

    dJ(0)(0, 0) = 0;
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) = 0;
    dJ(0)(1, 0) = 0;
    dJ(0)(1, 1) = (2 * z) / pow(y, 3);
    dJ(0)(1, 2) = -pow(y, -2);
    dJ(0)(2, 0) = 0;
    dJ(0)(2, 1) = -pow(y, -2);
    dJ(0)(2, 2) = 0;
    dJ(1)(0, 0) = 0;
    dJ(1)(0, 1) = pow(y, -2);
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 0) = pow(y, -2);
    dJ(1)(1, 1) = (-2 * x) / pow(y, 3);
    dJ(1)(1, 2) = 0;
    dJ(1)(2, 0) = 0;
    dJ(1)(2, 1) = 0;
    dJ(1)(2, 2) = 0;
    dJ(2)(0, 0) =
        (2 -
         (4 * pow(x, 2) * pow(2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2), 2)) /
             pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                     4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                     4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
                 1.5) +
         (2 * (2 * r0 * (r0 - r1) + 3 * pow(x, 2) + pow(z, 2))) /
             sqrt(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                  4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                  4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)))) /
        pow(r0 - r1, 2);
    dJ(2)(0, 1) =
        (-8 * x * y * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(0, 2) =
        (16 * x * (-pow(r0, 2) + pow(y, 2)) * z) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(1, 0) =
        (-8 * x * y * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(1, 1) =
        (4 * (pow(x, 2) + pow(z, 2)) *
         (4 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(1, 2) =
        (-8 * y * z * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(2, 0) =
        (16 * x * (-pow(r0, 2) + pow(y, 2)) * z) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(2, 1) =
        (-8 * y * z * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(2, 2) =
        (2 -
         (4 * pow(z, 2) * pow(2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2), 2)) /
             pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                     4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                     4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
                 1.5) +
         (2 * (2 * r0 * (r0 - r1) + pow(x, 2) + 3 * pow(z, 2))) /
             sqrt(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                  4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                  4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)))) /
        pow(r0 - r1, 2);
    break;

  case PatchPiece::minus_x:
    J(0)(0) = z / pow(x, 2);
    J(0)(1) = 0;
    J(0)(2) = -(1 / x);
    J(1)(0) = -(y / pow(x, 2));
    J(1)(1) = 1 / x;
    J(1)(2) = 0;
    J(2)
    (0) = (4 * x) /
          sqrt(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
               4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
               4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)));
    J(2)
    (1) =
        (2 * y *
         (1 +
          (2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2)) /
              sqrt(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                   4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                   4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2))))) /
        pow(r0 - r1, 2);
    J(2)
    (2) =
        (2 * z *
         (1 +
          (2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2)) /
              sqrt(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                   4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                   4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2))))) /
        pow(r0 - r1, 2);

    dJ(0)(0, 0) = (-2 * z) / pow(x, 3);
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) = pow(x, -2);
    dJ(0)(1, 0) = 0;
    dJ(0)(1, 1) = 0;
    dJ(0)(1, 2) = 0;
    dJ(0)(2, 0) = pow(x, -2);
    dJ(0)(2, 1) = 0;
    dJ(0)(2, 2) = 0;
    dJ(1)(0, 0) = (2 * y) / pow(x, 3);
    dJ(1)(0, 1) = -pow(x, -2);
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 0) = -pow(x, -2);
    dJ(1)(1, 1) = 0;
    dJ(1)(1, 2) = 0;
    dJ(1)(2, 0) = 0;
    dJ(1)(2, 1) = 0;
    dJ(1)(2, 2) = 0;
    dJ(2)(0, 0) =
        (4 * (pow(y, 2) + pow(z, 2)) *
         (4 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(0, 1) =
        (-8 * x * y * (2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(0, 2) =
        (-8 * x * z * (2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(1, 0) =
        (-8 * x * y * (2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(1, 1) =
        (2 -
         (4 * pow(y, 2) * pow(2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2), 2)) /
             pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                     4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                     4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
                 1.5) +
         (2 * (2 * r0 * (r0 - r1) + 3 * pow(y, 2) + pow(z, 2))) /
             sqrt(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                  4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                  4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)))) /
        pow(r0 - r1, 2);
    dJ(2)(1, 2) =
        (16 * (-pow(r0, 2) + pow(x, 2)) * y * z) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(2, 0) =
        (-8 * x * z * (2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(2, 1) =
        (16 * (-pow(r0, 2) + pow(x, 2)) * y * z) /
        pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(2, 2) =
        (2 -
         (4 * pow(z, 2) * pow(2 * r0 * (r0 - r1) + pow(y, 2) + pow(z, 2), 2)) /
             pow(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                     4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                     4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)),
                 1.5) +
         (2 * (2 * r0 * (r0 - r1) + pow(y, 2) + 3 * pow(z, 2))) /
             sqrt(4 * pow(r1, 2) * pow(x, 2) + pow(pow(y, 2) + pow(z, 2), 2) +
                  4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                  4 * r0 * r1 * (2 * pow(x, 2) + pow(y, 2) + pow(z, 2)))) /
        pow(r0 - r1, 2);
    break;

  case PatchPiece::minus_y:
    J(0)(0) = 0;
    J(0)(1) = z / pow(y, 2);
    J(0)(2) = -(1 / y);
    J(1)(0) = -(1 / y);
    J(1)(1) = x / pow(y, 2);
    J(1)(2) = 0;
    J(2)
    (0) =
        (2 * x *
         (1 +
          (2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2)) /
              sqrt(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                   4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                   4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2))))) /
        pow(r0 - r1, 2);
    J(2)
    (1) = (4 * y) /
          sqrt(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
               4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
               4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)));
    J(2)
    (2) =
        (2 * z *
         (1 +
          (2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2)) /
              sqrt(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                   4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                   4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2))))) /
        pow(r0 - r1, 2);

    dJ(0)(0, 0) = 0;
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) = 0;
    dJ(0)(1, 0) = 0;
    dJ(0)(1, 1) = (-2 * z) / pow(y, 3);
    dJ(0)(1, 2) = pow(y, -2);
    dJ(0)(2, 0) = 0;
    dJ(0)(2, 1) = pow(y, -2);
    dJ(0)(2, 2) = 0;
    dJ(1)(0, 0) = 0;
    dJ(1)(0, 1) = pow(y, -2);
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 0) = pow(y, -2);
    dJ(1)(1, 1) = (-2 * x) / pow(y, 3);
    dJ(1)(1, 2) = 0;
    dJ(1)(2, 0) = 0;
    dJ(1)(2, 1) = 0;
    dJ(1)(2, 2) = 0;
    dJ(2)(0, 0) =
        (2 -
         (4 * pow(x, 2) * pow(2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2), 2)) /
             pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                     4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                     4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
                 1.5) +
         (2 * (2 * r0 * (r0 - r1) + 3 * pow(x, 2) + pow(z, 2))) /
             sqrt(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                  4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                  4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)))) /
        pow(r0 - r1, 2);
    dJ(2)(0, 1) =
        (-8 * x * y * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(0, 2) =
        (16 * x * (-pow(r0, 2) + pow(y, 2)) * z) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(1, 0) =
        (-8 * x * y * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(1, 1) =
        (4 * (pow(x, 2) + pow(z, 2)) *
         (4 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(1, 2) =
        (-8 * y * z * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(2, 0) =
        (16 * x * (-pow(r0, 2) + pow(y, 2)) * z) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(2, 1) =
        (-8 * y * z * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2))) /
        pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
            1.5);
    dJ(2)(2, 2) =
        (2 -
         (4 * pow(z, 2) * pow(2 * r0 * (r0 - r1) + pow(x, 2) + pow(z, 2), 2)) /
             pow(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                     4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                     4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)),
                 1.5) +
         (2 * (2 * r0 * (r0 - r1) + pow(x, 2) + 3 * pow(z, 2))) /
             sqrt(4 * pow(r1, 2) * pow(y, 2) + pow(pow(x, 2) + pow(z, 2), 2) +
                  4 * pow(r0, 2) * (pow(x, 2) + pow(y, 2) + pow(z, 2)) -
                  4 * r0 * r1 * (pow(x, 2) + 2 * pow(y, 2) + pow(z, 2)))) /
        pow(r0 - r1, 2);
    break;

  case PatchPiece::plus_z:
    J(0)(0) = -(1 / z);
    J(0)(1) = 0;
    J(0)(2) = x / pow(z, 2);
    J(1)(0) = 0;
    J(1)(1) = 1 / z;
    J(1)(2) = -(y / pow(z, 2));
    J(2)
    (0) = (2 * x *
           (1 + (2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) /
                    sqrt((pow(x, 2) + pow(y, 2)) *
                             (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                         4 * pow(r0 - r1, 2) * pow(z, 2)))) /
          pow(r0 - r1, 2);
    J(2)
    (1) = (2 * y *
           (1 + (2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) /
                    sqrt((pow(x, 2) + pow(y, 2)) *
                             (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                         4 * pow(r0 - r1, 2) * pow(z, 2)))) /
          pow(r0 - r1, 2);
    J(2)
    (2) = (4 * z) / sqrt((pow(x, 2) + pow(y, 2)) *
                             (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                         4 * pow(r0 - r1, 2) * pow(z, 2));

    dJ(0)(0, 0) = 0;
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) = pow(z, -2);
    dJ(0)(1, 0) = 0;
    dJ(0)(1, 1) = 0;
    dJ(0)(1, 2) = 0;
    dJ(0)(2, 0) = pow(z, -2);
    dJ(0)(2, 1) = 0;
    dJ(0)(2, 2) = (-2 * x) / pow(z, 3);
    dJ(1)(0, 0) = 0;
    dJ(1)(0, 1) = 0;
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 0) = 0;
    dJ(1)(1, 1) = 0;
    dJ(1)(1, 2) = -pow(z, -2);
    dJ(1)(2, 0) = 0;
    dJ(1)(2, 1) = -pow(z, -2);
    dJ(1)(2, 2) = (2 * y) / pow(z, 3);
    dJ(2)(0, 0) =
        (2 -
         (4 * pow(x, 2) * pow(2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2), 2)) /
             pow((pow(x, 2) + pow(y, 2)) *
                         (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                     4 * pow(r0 - r1, 2) * pow(z, 2),
                 1.5) +
         (2 * (2 * r0 * (r0 - r1) + 3 * pow(x, 2) + pow(y, 2))) /
             sqrt((pow(x, 2) + pow(y, 2)) *
                      (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                  4 * pow(r0 - r1, 2) * pow(z, 2))) /
        pow(r0 - r1, 2);
    dJ(2)(0, 1) = (16 * x * y * (-pow(r0, 2) + pow(z, 2))) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    dJ(2)(0, 2) = (-8 * x * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) * z) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    dJ(2)(1, 0) = (16 * x * y * (-pow(r0, 2) + pow(z, 2))) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    dJ(2)(1, 1) =
        (2 -
         (4 * pow(y, 2) * pow(2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2), 2)) /
             pow((pow(x, 2) + pow(y, 2)) *
                         (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                     4 * pow(r0 - r1, 2) * pow(z, 2),
                 1.5) +
         (2 * (2 * r0 * (r0 - r1) + pow(x, 2) + 3 * pow(y, 2))) /
             sqrt((pow(x, 2) + pow(y, 2)) *
                      (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                  4 * pow(r0 - r1, 2) * pow(z, 2))) /
        pow(r0 - r1, 2);
    dJ(2)(1, 2) = (-8 * y * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) * z) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    dJ(2)(2, 0) = (-8 * x * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) * z) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    dJ(2)(2, 1) = (-8 * y * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) * z) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    dJ(2)(2, 2) = (4 * (pow(x, 2) + pow(y, 2)) *
                   (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2))) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    break;

  case PatchPiece::minus_z:
    J(0)(0) = -(1 / z);
    J(0)(1) = 0;
    J(0)(2) = x / pow(z, 2);
    J(1)(0) = 0;
    J(1)(1) = -(1 / z);
    J(1)(2) = y / pow(z, 2);
    J(2)
    (0) = (2 * x *
           (1 + (2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) /
                    sqrt((pow(x, 2) + pow(y, 2)) *
                             (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                         4 * pow(r0 - r1, 2) * pow(z, 2)))) /
          pow(r0 - r1, 2);
    J(2)
    (1) = (2 * y *
           (1 + (2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) /
                    sqrt((pow(x, 2) + pow(y, 2)) *
                             (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                         4 * pow(r0 - r1, 2) * pow(z, 2)))) /
          pow(r0 - r1, 2);
    J(2)
    (2) = (4 * z) / sqrt((pow(x, 2) + pow(y, 2)) *
                             (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                         4 * pow(r0 - r1, 2) * pow(z, 2));

    dJ(0)(0, 0) = 0;
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) = pow(z, -2);
    dJ(0)(1, 0) = 0;
    dJ(0)(1, 1) = 0;
    dJ(0)(1, 2) = 0;
    dJ(0)(2, 0) = pow(z, -2);
    dJ(0)(2, 1) = 0;
    dJ(0)(2, 2) = (-2 * x) / pow(z, 3);
    dJ(1)(0, 0) = 0;
    dJ(1)(0, 1) = 0;
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 0) = 0;
    dJ(1)(1, 1) = 0;
    dJ(1)(1, 2) = pow(z, -2);
    dJ(1)(2, 0) = 0;
    dJ(1)(2, 1) = pow(z, -2);
    dJ(1)(2, 2) = (-2 * y) / pow(z, 3);
    dJ(2)(0, 0) =
        (2 -
         (4 * pow(x, 2) * pow(2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2), 2)) /
             pow((pow(x, 2) + pow(y, 2)) *
                         (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                     4 * pow(r0 - r1, 2) * pow(z, 2),
                 1.5) +
         (2 * (2 * r0 * (r0 - r1) + 3 * pow(x, 2) + pow(y, 2))) /
             sqrt((pow(x, 2) + pow(y, 2)) *
                      (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                  4 * pow(r0 - r1, 2) * pow(z, 2))) /
        pow(r0 - r1, 2);
    dJ(2)(0, 1) = (16 * x * y * (-pow(r0, 2) + pow(z, 2))) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    dJ(2)(0, 2) = (-8 * x * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) * z) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    dJ(2)(1, 0) = (16 * x * y * (-pow(r0, 2) + pow(z, 2))) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    dJ(2)(1, 1) =
        (2 -
         (4 * pow(y, 2) * pow(2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2), 2)) /
             pow((pow(x, 2) + pow(y, 2)) *
                         (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                     4 * pow(r0 - r1, 2) * pow(z, 2),
                 1.5) +
         (2 * (2 * r0 * (r0 - r1) + pow(x, 2) + 3 * pow(y, 2))) /
             sqrt((pow(x, 2) + pow(y, 2)) *
                      (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                  4 * pow(r0 - r1, 2) * pow(z, 2))) /
        pow(r0 - r1, 2);
    dJ(2)(1, 2) = (-8 * y * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) * z) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    dJ(2)(2, 0) = (-8 * x * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) * z) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    dJ(2)(2, 1) = (-8 * y * (2 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) * z) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
    dJ(2)(2, 2) = (4 * (pow(x, 2) + pow(y, 2)) *
                   (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2))) /
                  pow((pow(x, 2) + pow(y, 2)) *
                              (4 * r0 * (r0 - r1) + pow(x, 2) + pow(y, 2)) +
                          4 * pow(r0 - r1, 2) * pow(z, 2),
                      1.5);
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

CCTK_HOST CCTK_DEVICE auto
dlocal_dglobal(const PatchParams &par, int patch,
               const svec_t &local_coords) -> std_tuple<svec_t, jac_t> {
  const auto data{d2local_dglobal2(par, patch, local_coords)};
  return std_make_tuple(std::get<0>(data), std::get<1>(data));
}

CCTK_HOST CCTK_DEVICE auto d2local_dglobal2(const PatchParams &par, int patch,
                                            const svec_t &local_coords)
    -> std_tuple<svec_t, jac_t, djac_t> {
  const auto local_to_global_result{local2global(par, patch, local_coords)};
  const auto jacobian_results{
      cubed_sphere_jacs(par, patch, local_to_global_result)};

  return std_make_tuple(local_to_global_result, std::get<0>(jacobian_results),
                        std::get<1>(jacobian_results));
}

static inline auto make_patch(const PatchPiece &p,
                              const PatchParams &par) -> Patch {

  const auto twice_overlap = 2 * par.patch_overlap;
  const CCTK_REAL angular_delta = 2.0 / par.angular_cells;
  const CCTK_REAL radial_delta = 2.0 / par.radial_cells;
  const CCTK_REAL cart_delta = 2.0 * par.inner_boundary / par.angular_cells;

  // Setup data for the most common patch type: Non-cartesian
  Patch patch{};

  patch.ncells = {par.angular_cells + twice_overlap,
                  par.angular_cells + twice_overlap,
                  par.radial_cells + par.patch_overlap};

  patch.xmin = {
      CCTK_REAL{-1.0} - par.patch_overlap * angular_delta,
      CCTK_REAL{-1.0} - par.patch_overlap * angular_delta,
      CCTK_REAL{-1.0} - par.patch_overlap * radial_delta,
  };

  patch.xmax = {
      CCTK_REAL{1.0} + par.patch_overlap * angular_delta,
      CCTK_REAL{1.0} + par.patch_overlap * angular_delta,
      CCTK_REAL{1.0},
  };

  patch.is_cartesian = false;
  patch.c_is_radial = true;

  PatchFace ob{true, -1};
  PatchFace co{false, static_cast<int>(PatchPiece::cartesian)};
  PatchFace px{false, static_cast<int>(PatchPiece::plus_x)};
  PatchFace mx{false, static_cast<int>(PatchPiece::minus_x)};
  PatchFace py{false, static_cast<int>(PatchPiece::plus_y)};
  PatchFace my{false, static_cast<int>(PatchPiece::minus_y)};
  PatchFace pz{false, static_cast<int>(PatchPiece::plus_z)};
  PatchFace mz{false, static_cast<int>(PatchPiece::minus_z)};

  switch (p) {

  case PatchPiece::cartesian:
    patch.name = "Cartesian";
    patch.ncells = {par.angular_cells + twice_overlap,
                    par.angular_cells + twice_overlap,
                    par.angular_cells + twice_overlap};

    patch.xmin = {
        -par.inner_boundary - par.patch_overlap * cart_delta,
        -par.inner_boundary - par.patch_overlap * cart_delta,
        -par.inner_boundary - par.patch_overlap * cart_delta,
    };

    patch.xmax = {
        par.inner_boundary + par.patch_overlap * cart_delta,
        par.inner_boundary + par.patch_overlap * cart_delta,
        par.inner_boundary + par.patch_overlap * cart_delta,
    };

    patch.faces = {{mx, my, mz}, {px, py, pz}};

    patch.is_cartesian = true;
    patch.c_is_radial = false;

    break;

  case PatchPiece::plus_x:
    patch.name = "Plus X";
    patch.faces = {{mz, my, co}, {pz, py, ob}};
    break;

  case PatchPiece::minus_x:
    patch.name = "Minus X";
    patch.faces = {{mz, py, co}, {pz, my, ob}};
    break;

  case PatchPiece::plus_y:
    patch.name = "Plus Y";
    patch.faces = {{mz, px, co}, {pz, mx, ob}};
    break;

  case PatchPiece::minus_y:
    patch.name = "Minus Y";
    patch.faces = {{mz, mx, co}, {pz, px, ob}};
    break;

  case PatchPiece::plus_z:
    patch.name = "Plus Z";
    patch.faces = {{px, my, co}, {mx, py, ob}};
    break;

  case PatchPiece::minus_z:
    patch.name = "Minus Z";
    patch.faces = {{mx, my, co}, {px, py, ob}};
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
  return PatchSystem{.name = "Cubed Sphere",
                     .id_tag = PatchSystems::cubed_spehre,
                     .patches = {make_patch(PatchPiece::cartesian, par),
                                 make_patch(PatchPiece::plus_x, par),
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
  const int cube{static_cast<int>(PatchPiece::cartesian)};

  PatchParams nominal_par{par};
  nominal_par.patch_overlap = 0;
  const auto nominal{make_system(nominal_par)};
  const auto boxes{UnitTests::sampling_boxes(
      nominal, make_system(par), UnitTests::cube_shell_band(r0, r1))};

  const auto l2g{
      [&](int p, const svec_t &l) { return local2global(par, p, l); }};
  const auto g2l{[&](const svec_t &g) { return global2local(par, g); }};
  const auto d2{
      [&](int p, const svec_t &l) { return d2local_dglobal2(par, p, l); }};

  std::vector<int> shells{};
  for (int p = cube + 1; p < npatches; ++p) {
    shells.push_back(p);
  }

  bool all_pass{true};

  all_pass =
      UnitTests::check_spacing("Cubed sphere", nominal, make_system(par)) &&
      all_pass;

  {
    std::uniform_real_distribution<CCTK_REAL> r_dist{0.0, r1};
    const auto sample_global{[&]() {
      const CCTK_REAL r{r_dist(engine)};
      const svec_t dir{UnitTests::random_direction(engine)};
      return svec_t{r * dir(0), r * dir(1), r * dir(2)};
    }};
    all_pass = UnitTests::check_global_roundtrips(
                   "Cubed sphere", repetitions, r1, sample_global, l2g, g2l) &&
               all_pass;
  }

  all_pass =
      UnitTests::check_local_roundtrips("Cubed sphere", nominal, boxes,
                                        repetitions, engine, r1, l2g, g2l) &&
      all_pass;

  {
    const svec_t global_coords{r0 + (r1 - r0) / CCTK_REAL{2.0}, CCTK_REAL{0.0},
                               CCTK_REAL{0.0}};
    const auto owner{get_owner_patch(par, global_coords)};

    if (owner != PatchPiece::plus_x) {
      CCTK_VINFO("Cubed sphere: patch owner test \033[1;31mFAILED\033[0m. "
                 "Expected owner patch %i but got patch %i",
                 static_cast<int>(PatchPiece::plus_x), static_cast<int>(owner));
      all_pass = false;
    }
  }

  // The cube patch is the identity map.
  for (std::size_t rep = 0; rep < repetitions; ++rep) {
    const svec_t l{UnitTests::sample(engine, boxes.at(cube))};
    const svec_t g{local2global(par, cube, l)};
    if (!near(g, l, r1)) {
      CCTK_VINFO("Cubed sphere: cube identity check \033[1;31mFAILED\033[0m. "
                 "Local (%.16f, %.16f, %.16f) -> global (%.16f, %.16f, %.16f)",
                 l(0), l(1), l(2), g(0), g(1), g(2));
      all_pass = false;
    }
  }

  // Each shell blends the flat cube face at c = -1 (distance r0 from the
  // origin along its axis) into the sphere r = r1 at c = 1, where the angular
  // coordinates are gnomonic (equidistant in tan).
  const auto axis{[cube](int q) { return UnitTests::shell_axis(q, cube + 1); }};
  const auto expected{
      [&](const svec_t &n, const svec_t &A, const svec_t &B, const svec_t &l) {
        using std::sqrt;
        const CCTK_REAL a{l(0)};
        const CCTK_REAL b{l(1)};
        const CCTK_REAL c{l(2)};
        const CCTK_REAL s{
            ((1 - c) * r0 + (1 + c) * r1) /
            (sqrt(CCTK_REAL{2}) * sqrt(2 + (a * a + b * b) * (1 + c)))};
        svec_t g{0.0, 0.0, 0.0};
        for (int d = 0; d < dim; ++d) {
          g(d) = s * (n(d) + a * A(d) + b * B(d));
        }
        return g;
      }};
  all_pass = UnitTests::check_shell_map("Cubed sphere", nominal, shells, boxes,
                                        repetitions, engine, r1, l2g, axis,
                                        expected) &&
             all_pass;

  const auto sample_local{
      [&](int p) { return UnitTests::sample(engine, boxes.at(p)); }};
  const auto step_size{[&](int p, const svec_t &, const svec_t &g0, int m) {
    if (p == cube) {
      return r0;
    }
    return m == 2 ? 2 * UnitTests::norm(g0) / (r1 - r0) : CCTK_REAL{1};
  }};
  all_pass = UnitTests::check_jacobians("Cubed sphere", npatches, repetitions,
                                        r1, l2g, d2, sample_local, step_size) &&
             all_pass;

  return all_pass;
}

} // namespace CapyrX::MultiPatch::CubedSphere
