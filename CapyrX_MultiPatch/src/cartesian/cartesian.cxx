#include "cartesian.hxx"
#include "multipatch.hxx"
#include "patch_systems.hxx"
#include "type_aliases.hxx"
#include "unit_tests.hxx"

#include <algorithm>
#include <cmath>
#include <random>

namespace CapyrX::MultiPatch::Cartesian {

CCTK_HOST CCTK_DEVICE auto global2local(const PatchParams &,
                                        const svec_t &global_coords)
    -> std_tuple<int, svec_t> {
  return std_make_tuple(0, global_coords);
}

CCTK_HOST CCTK_DEVICE auto local2global(const PatchParams &p, int patch,
                                        const svec_t &local_coords) -> svec_t {
  const auto x_dx{dlocal_dglobal(p, patch, local_coords)};
  return std::get<0>(x_dx);
}

CCTK_HOST CCTK_DEVICE auto dlocal_dglobal(const PatchParams &p, int patch,
                                          const svec_t &local_coords)
    -> std_tuple<svec_t, jac_t> {
  const auto x_dx_ddx{d2local_dglobal2(p, patch, local_coords)};
  return std_make_tuple(std::get<0>(x_dx_ddx), std::get<1>(x_dx_ddx));
}

CCTK_HOST CCTK_DEVICE auto d2local_dglobal2(const PatchParams &, int,
                                            const svec_t &local_coords)
    -> std_tuple<svec_t, jac_t, djac_t> {
  using namespace Arith;

  jac_t J{};
  J(0)(0) = 1.0;
  J(0)(1) = 0.0;
  J(0)(2) = 0.0;
  J(1)(0) = 0.0;
  J(1)(1) = 1.0;
  J(1)(2) = 0.0;
  J(2)(0) = 0.0;
  J(2)(1) = 0.0;
  J(2)(2) = 1.0;

  const auto dJ = zero<vec<smat<CCTK_REAL, dim>, dim> >()();

  return std_make_tuple(local_coords, J, dJ);
}

auto make_system(const PatchParams &p) -> PatchSystem {
  const PatchFace ob{.is_outer_boundary = true, .other_patch = -1};

  const Patch patch{.name = "Cartesian",
                    .ncells = {p.ncells_i, p.ncells_j, p.ncells_k},
                    .xmin = {p.xmin, p.ymin, p.zmin},
                    .xmax = {p.xmax, p.ymax, p.zmax},
                    .is_cartesian = true,
                    .faces = {{ob, ob, ob}, {ob, ob, ob}}};

  return PatchSystem{.name = "Cartesian",
                     .id_tag = PatchSystems::cartesian,
                     .patches = {patch}};
}

auto unit_test(std::size_t repetitions, std::size_t seed,
               const PatchParams &par) -> bool {
  using UnitTests::near;

  UnitTests::engine_t engine{
      static_cast<UnitTests::engine_t::result_type>(seed)};

  const CCTK_REAL length{
      std::max({std::abs(par.xmin), std::abs(par.xmax), std::abs(par.ymin),
                std::abs(par.ymax), std::abs(par.zmin), std::abs(par.zmax)})};

  const auto system{make_system(par)};
  const auto boxes{UnitTests::sampling_boxes(system, system)};

  const auto l2g{
      [&](int p, const svec_t &l) { return local2global(par, p, l); }};
  const auto g2l{[&](const svec_t &g) { return global2local(par, g); }};
  const auto d2{
      [&](int p, const svec_t &l) { return d2local_dglobal2(par, p, l); }};
  const auto sample_local{
      [&](int p) { return UnitTests::sample(engine, boxes.at(p)); }};

  bool all_pass{true};

  all_pass = UnitTests::check_global_roundtrips(
                 "Cartesian", repetitions, length,
                 [&]() { return sample_local(0); }, l2g, g2l) &&
             all_pass;

  all_pass =
      UnitTests::check_local_roundtrips("Cartesian", system, boxes, repetitions,
                                        engine, length, l2g, g2l) &&
      all_pass;

  // The map is the identity: check the box corners and random samples.
  const auto check{[&](const svec_t &l) {
    const svec_t g{local2global(par, 0, l)};
    if (!near(g, l, length)) {
      CCTK_VINFO("Cartesian: identity check \033[1;31mFAILED\033[0m. Local "
                 "(%.16f, %.16f, %.16f) -> global (%.16f, %.16f, %.16f)",
                 l(0), l(1), l(2), g(0), g(1), g(2));
      all_pass = false;
    }
  }};
  for (int corner = 0; corner < 8; ++corner) {
    check(svec_t{corner & 1 ? par.xmax : par.xmin,
                 corner & 2 ? par.ymax : par.ymin,
                 corner & 4 ? par.zmax : par.zmin});
  }
  for (std::size_t rep = 0; rep < repetitions; ++rep) {
    check(sample_local(0));
  }

  const auto step_size{
      [&](int, const svec_t &, const svec_t &, int) { return length; }};
  all_pass = UnitTests::check_jacobians("Cartesian", 1, repetitions, length,
                                        l2g, d2, sample_local, step_size) &&
             all_pass;

  return all_pass;
}

} // namespace CapyrX::MultiPatch::Cartesian
