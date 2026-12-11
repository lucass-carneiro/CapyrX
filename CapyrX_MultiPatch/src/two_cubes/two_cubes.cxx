#include "two_cubes.hxx"
#include "unit_tests.hxx"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>

namespace CapyrX::MultiPatch::TwoCubes {

enum class PatchPiece : int { left = 0, right = 1 };

static inline CCTK_HOST CCTK_DEVICE auto
get_owner_patch(const PatchParams &par,
                const svec_t &global_coords) -> PatchPiece {
  const auto x{global_coords(0)};
  const auto interface{(par.xmax + par.xmin) / 2.0};

  if (x <= interface) {
    return PatchPiece::left;
  } else {
    return PatchPiece::right;
  }
}

CCTK_HOST CCTK_DEVICE auto
global2local(const PatchParams &par,
             const svec_t &global_coords) -> std_tuple<int, svec_t> {
  const auto xmin{par.xmin};
  const auto xmax{par.xmax};

  const auto ymin{par.ymin};
  const auto ymax{par.ymax};

  const auto zmin{par.zmin};
  const auto zmax{par.zmax};

  const auto bend{par.bend};

  const auto x{global_coords(0)};
  const auto y{global_coords(1)};
  const auto z{global_coords(2)};

  const auto patch{get_owner_patch(par, global_coords)};

  svec_t local_coords{0.0, 0.0, 0.0};

  switch (patch) {

  case PatchPiece::left:
    local_coords(0) = 3 + (4 * (x - xmax)) / (xmax - xmin);
    local_coords(1) =
        1 + (2 * (xmax - xmin) * (y - ymax)) /
                (2 * bend * (-x + xmin) + (xmax - xmin) * (ymax - ymin));
    local_coords(2) = (-2 * z + zmax + zmin) / (-zmax + zmin);
    break;

  case PatchPiece::right:
    local_coords(0) = 1 + (4 * (x - xmax)) / (xmax - xmin);
    local_coords(1) =
        1 + (2 * (xmax - xmin) * (y - ymax)) /
                (2 * bend * (x - xmax) + (xmax - xmin) * (ymax - ymin));
    local_coords(2) = (-2 * z + zmax + zmin) / (-zmax + zmin);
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
  const auto xmin{par.xmin};
  const auto xmax{par.xmax};

  const auto ymin{par.ymin};
  const auto ymax{par.ymax};

  const auto zmin{par.zmin};
  const auto zmax{par.zmax};

  const auto bend{par.bend};

  const auto a{local_coords(0)};
  const auto b{local_coords(1)};
  const auto c{local_coords(2)};

  svec_t global_coords = {0.0, 0.0, 0.0};

  switch (static_cast<PatchPiece>(patch)) {

  case PatchPiece::left:
    global_coords(0) = ((1 + a) * (xmax - xmin)) / 4. + xmin;
    global_coords(1) =
        ymax - ((-1 + b) * (bend + a * bend - 2 * ymax + 2 * ymin)) / 4.;
    global_coords(2) = (zmax + c * zmax + zmin - c * zmin) / 2.;
    break;

  case PatchPiece::right:
    global_coords(0) = ((3 + a) * xmax + xmin - a * xmin) / 4.;
    global_coords(1) =
        ((-1 + a) * (-1 + b) * bend + 2 * (ymax + b * ymax + ymin - b * ymin)) /
        4.;
    global_coords(2) = (zmax + c * zmax + zmin - c * zmin) / 2.;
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
get_jacs(const PatchParams &par, int patch,
         const svec_t &global_coords) -> std_tuple<jac_t, djac_t> {
  using std::pow;

  jac_t J{};
  djac_t dJ{};

  const auto xmin{par.xmin};
  const auto xmax{par.xmax};

  const auto ymin{par.ymin};
  const auto ymax{par.ymax};

  const auto zmin{par.zmin};
  const auto zmax{par.zmax};

  const auto bend{par.bend};

  const auto x{global_coords(0)};
  const auto y{global_coords(1)};

  switch (static_cast<PatchPiece>(patch)) {

  case PatchPiece::left:
    J(0)(0) = 4 / (xmax - xmin);
    J(0)(1) = 0;
    J(0)(2) = 0;
    J(1)
    (0) = (4 * bend * (xmax - xmin) * (y - ymax)) /
          pow(2 * bend * (-x + xmin) + (xmax - xmin) * (ymax - ymin), 2);
    J(1)
    (1) = (2 * (xmax - xmin)) /
          (2 * bend * (-x + xmin) + (xmax - xmin) * (ymax - ymin));
    J(1)(2) = 0;
    J(2)(0) = 0;
    J(2)(1) = 0;
    J(2)(2) = 2 / (zmax - zmin);

    dJ(0)(0, 0) = 0;
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) = 0;
    dJ(0)(1, 0) = 0;
    dJ(0)(1, 1) = 0;
    dJ(0)(1, 2) = 0;
    dJ(0)(2, 0) = 0;
    dJ(0)(2, 1) = 0;
    dJ(0)(2, 2) = 0;
    dJ(1)(0, 0) =
        (16 * pow(bend, 2) * (xmax - xmin) * (y - ymax)) /
        pow(2 * bend * (-x + xmin) + (xmax - xmin) * (ymax - ymin), 3);
    dJ(1)(0, 1) =
        (4 * bend * (xmax - xmin)) /
        pow(2 * bend * (-x + xmin) + (xmax - xmin) * (ymax - ymin), 2);
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 0) =
        (4 * bend * (xmax - xmin)) /
        pow(2 * bend * (-x + xmin) + (xmax - xmin) * (ymax - ymin), 2);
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

  case PatchPiece::right:
    J(0)(0) = 4 / (xmax - xmin);
    J(0)(1) = 0;
    J(0)(2) = 0;
    J(1)
    (0) = (-4 * bend * (xmax - xmin) * (y - ymax)) /
          pow(2 * bend * (x - xmax) + (xmax - xmin) * (ymax - ymin), 2);
    J(1)
    (1) = (2 * (xmax - xmin)) /
          (2 * bend * (x - xmax) + (xmax - xmin) * (ymax - ymin));
    J(1)(2) = 0;
    J(2)(0) = 0;
    J(2)(1) = 0;
    J(2)(2) = 2 / (zmax - zmin);

    dJ(0)(0, 0) = 0;
    dJ(0)(0, 1) = 0;
    dJ(0)(0, 2) = 0;
    dJ(0)(1, 0) = 0;
    dJ(0)(1, 1) = 0;
    dJ(0)(1, 2) = 0;
    dJ(0)(2, 0) = 0;
    dJ(0)(2, 1) = 0;
    dJ(0)(2, 2) = 0;
    dJ(1)(0, 0) = (16 * pow(bend, 2) * (xmax - xmin) * (y - ymax)) /
                  pow(2 * bend * (x - xmax) + (xmax - xmin) * (ymax - ymin), 3);
    dJ(1)(0, 1) = (4 * bend * (-xmax + xmin)) /
                  pow(2 * bend * (x - xmax) + (xmax - xmin) * (ymax - ymin), 2);
    dJ(1)(0, 2) = 0;
    dJ(1)(1, 0) = (4 * bend * (-xmax + xmin)) /
                  pow(2 * bend * (x - xmax) + (xmax - xmin) * (ymax - ymin), 2);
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
  const auto jacobian_results{get_jacs(par, patch, local_to_global_result)};

  return std_make_tuple(local_to_global_result, std::get<0>(jacobian_results),
                        std::get<1>(jacobian_results));
}

static inline auto make_patch(const PatchPiece &p,
                              const PatchParams &par) -> Patch {

  // Each patch spans [-1, 1] in local a over ncells_x cells.
  const CCTK_REAL dx{CCTK_REAL{2} / par.ncells_x};

  const PatchFace ob{true, -1};
  const PatchFace lc{false, static_cast<int>(PatchPiece::left)};
  const PatchFace rc{false, static_cast<int>(PatchPiece::right)};

  // Common patch data
  Patch patch{};

  patch.ncells = {par.ncells_x + par.patch_overlap, par.ncells_y, par.ncells_z};

  patch.is_cartesian = false;

  // Specific patch data
  switch (p) {

  case PatchPiece::left: {
    patch.name = "Left";

    patch.faces = {{ob, ob, ob}, {rc, ob, ob}};

    patch.xmin = {
        CCTK_REAL{-1.0},
        CCTK_REAL{-1.0},
        CCTK_REAL{-1.0},
    };

    patch.xmax = {CCTK_REAL{1.0} + par.patch_overlap * dx, CCTK_REAL{1.0},
                  CCTK_REAL{1.0}};
    break;
  }

  case PatchPiece::right: {
    patch.name = "Right";

    patch.faces = {{lc, ob, ob}, {ob, ob, ob}};

    patch.xmin = {
        CCTK_REAL{-1.0} - par.patch_overlap * dx,
        CCTK_REAL{-1.0},
        CCTK_REAL{-1.0},
    };

    patch.xmax = {CCTK_REAL{1.0}, CCTK_REAL{1.0}, CCTK_REAL{1.0}};

    break;
  }

  default:
#if !defined(__CUDACC__) && !defined(__HIP_PLATFORM_AMD__) &&                  \
    !defined(__HIP_PLATFORM_HCC__) && !defined(__INTEL_LLVM_COMPILER)
    CCTK_VERROR("Unable to create patch. Unknown patch piece");
#else
    assert(false);
#endif
    break;
  } // namespace CapyrX::MultiPatch::TwoCubes

  return patch;
}

auto make_system(const PatchParams &par) -> PatchSystem {
  return PatchSystem{.name = "Two Cubes",
                     .id_tag = PatchSystems::two_cubes,
                     .patches = {make_patch(PatchPiece::left, par),
                                 make_patch(PatchPiece::right, par)}};
}

static auto unit_test_config(std::size_t repetitions,
                             UnitTests::engine_t &engine,
                             const PatchParams &par) -> bool {
  using UnitTests::near;

  constexpr int npatches{2};
  const int left{static_cast<int>(PatchPiece::left)};
  const int right{static_cast<int>(PatchPiece::right)};

  const CCTK_REAL length{
      std::max({std::abs(par.xmin), std::abs(par.xmax), std::abs(par.ymin),
                std::abs(par.ymax), std::abs(par.zmin), std::abs(par.zmax)})};

  PatchParams nominal_par{par};
  nominal_par.patch_overlap = 0;
  const auto nominal{make_system(nominal_par)};
  const auto boxes{UnitTests::sampling_boxes(nominal, make_system(par))};

  const auto l2g{
      [&](int p, const svec_t &l) { return local2global(par, p, l); }};
  const auto g2l{[&](const svec_t &g) { return global2local(par, g); }};
  const auto d2{
      [&](int p, const svec_t &l) { return d2local_dglobal2(par, p, l); }};

  char what[96];
  std::snprintf(what, sizeof what,
                "TwoCubes (bend %g, overlap %d, x in [%g, %g])",
                double(par.bend), int(par.patch_overlap), double(par.xmin),
                double(par.xmax));

  bool all_pass{true};

  all_pass =
      UnitTests::check_spacing(what, nominal, make_system(par)) && all_pass;

  {
    std::uniform_real_distribution<CCTK_REAL> x_dist{par.xmin, par.xmax};
    std::uniform_real_distribution<CCTK_REAL> y_dist{par.ymin, par.ymax};
    std::uniform_real_distribution<CCTK_REAL> z_dist{par.zmin, par.zmax};
    const auto sample_global{[&]() {
      const CCTK_REAL x{x_dist(engine)};
      const CCTK_REAL y{y_dist(engine)};
      const CCTK_REAL z{z_dist(engine)};
      return svec_t{x, y, z};
    }};
    all_pass = UnitTests::check_global_roundtrips(what, repetitions, length,
                                                  sample_global, l2g, g2l) &&
               all_pass;
  }

  all_pass = UnitTests::check_local_roundtrips(
                 what, nominal, boxes, repetitions, engine, length, l2g, g2l) &&
             all_pass;

  // Each patch is bilinear in (a, b) through its four corners and linear in c.
  // The outer x faces span [ymin, ymax]; at the interface the bend lifts the
  // lower edge to ymin + bend.
  {
    const CCTK_REAL xmid{(par.xmin + par.xmax) / 2};
    const CCTK_REAL corner_x[npatches][2]{{par.xmin, xmid}, {xmid, par.xmax}};
    const CCTK_REAL corner_ylo[npatches][2]{{par.ymin, par.ymin + par.bend},
                                            {par.ymin + par.bend, par.ymin}};

    const auto expected{[&](int p, const svec_t &l) {
      const CCTK_REAL wa{(1 + l(0)) / 2};
      const CCTK_REAL wb{(1 + l(1)) / 2};
      const CCTK_REAL x{(1 - wa) * corner_x[p][0] + wa * corner_x[p][1]};
      const CCTK_REAL ylo{(1 - wa) * corner_ylo[p][0] + wa * corner_ylo[p][1]};
      const CCTK_REAL y{(1 - wb) * ylo + wb * par.ymax};
      const CCTK_REAL z{par.zmin + (1 + l(2)) / 2 * (par.zmax - par.zmin)};
      return svec_t{x, y, z};
    }};

    const auto check{[&](int p, const svec_t &l) {
      const svec_t got{local2global(par, p, l)};
      const svec_t want{expected(p, l)};
      if (!near(got, want, length)) {
        CCTK_VINFO("%s: closed-form map check \033[1;31mFAILED\033[0m on "
                   "patch %i, local (%.16f, %.16f, %.16f): got (%.16f, %.16f, "
                   "%.16f), expected (%.16f, %.16f, %.16f)",
                   what, p, l(0), l(1), l(2), got(0), got(1), got(2), want(0),
                   want(1), want(2));
        all_pass = false;
      }
    }};

    for (const int p : {left, right}) {
      for (int ia = -1; ia <= 1; ++ia) {
        for (int ib = -1; ib <= 1; ++ib) {
          for (int ic = -1; ic <= 1; ++ic) {
            check(p, svec_t{CCTK_REAL(ia), CCTK_REAL(ib), CCTK_REAL(ic)});
          }
        }
      }
      for (std::size_t rep = 0; rep < repetitions; ++rep) {
        check(p, UnitTests::sample(engine, boxes.at(p)));
      }
    }
  }

  const auto sample_local{
      [&](int p) { return UnitTests::sample(engine, boxes.at(p)); }};
  const auto step_size{
      [](int, const svec_t &, const svec_t &, int) { return CCTK_REAL{1}; }};
  all_pass = UnitTests::check_jacobians(what, npatches, repetitions, length,
                                        l2g, d2, sample_local, step_size) &&
             all_pass;

  return all_pass;
}

auto unit_test(std::size_t repetitions, std::size_t seed,
               const PatchParams &par) -> bool {
  UnitTests::engine_t engine{
      static_cast<UnitTests::engine_t::result_type>(seed)};

  // The parfile bend is often zero, where the map is affine and its Jacobian
  // derivatives vanish, and its x extent is often 2, where global and local
  // spacings coincide. Also test a bent, overlapped grid with a wider x extent.
  PatchParams other{par};
  other.bend = CCTK_REAL{0.1} * (par.ymax - par.ymin);
  other.xmax = par.xmin + CCTK_REAL{1.5} * (par.xmax - par.xmin);
  other.patch_overlap = std::max(par.patch_overlap, CCTK_INT{2});

  bool all_pass{unit_test_config(repetitions, engine, par)};
  all_pass = unit_test_config(repetitions, engine, other) && all_pass;

  return all_pass;
}

} // namespace CapyrX::MultiPatch::TwoCubes
