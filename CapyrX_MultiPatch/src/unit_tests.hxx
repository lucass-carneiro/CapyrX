#ifndef CAPYRX_MULTIPATCH_UNIT_TESTS_HXX
#define CAPYRX_MULTIPATCH_UNIT_TESTS_HXX

#include "multipatch.hxx"
#include "type_aliases.hxx"

#include <cctk.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <random>
#include <vector>

namespace CapyrX::MultiPatch::UnitTests {

using engine_t = std::mt19937;

struct Box {
  svec_t lo{0.0, 0.0, 0.0};
  svec_t hi{0.0, 0.0, 0.0};
};

inline auto near(CCTK_REAL x, CCTK_REAL y, CCTK_REAL scale) -> bool {
  using std::abs;
  using std::max;
  using std::sqrt;
  const CCTK_REAL tol{sqrt(std::numeric_limits<CCTK_REAL>::epsilon())};
  return abs(x - y) <= tol * max({scale, abs(x), abs(y)});
}

inline auto near(const svec_t &x, const svec_t &y, CCTK_REAL scale) -> bool {
  return near(x(0), y(0), scale) && near(x(1), y(1), scale) &&
         near(x(2), y(2), scale);
}

inline auto dot(const svec_t &x, const svec_t &y) -> CCTK_REAL {
  return x(0) * y(0) + x(1) * y(1) + x(2) * y(2);
}

inline auto norm(const svec_t &x) -> CCTK_REAL { return std::sqrt(dot(x, x)); }

inline auto sample(engine_t &engine, const Box &box) -> svec_t {
  svec_t l{0.0, 0.0, 0.0};
  for (int d = 0; d < dim; ++d) {
    std::uniform_real_distribution<CCTK_REAL> dist{box.lo(d), box.hi(d)};
    l(d) = dist(engine);
  }
  return l;
}

inline auto nominal_box(const Patch &patch) -> Box {
  Box box{};
  for (int d = 0; d < dim; ++d) {
    box.lo(d) = patch.xmin[d];
    box.hi(d) = patch.xmax[d];
  }
  return box;
}

/**
 * Local sampling boxes: the nominal box of each patch (taken from a system
 * built with zero overlap), widened across every interpatch face by the larger
 * of the actual overlap band and band_fraction(p, d) of the patch width. The
 * fixed fraction keeps the band covered when the parfile sets patch_overlap =
 * 0.
 */
template <typename Fraction>
auto sampling_boxes(const PatchSystem &nominal, const PatchSystem &actual,
                    const Fraction &band_fraction) -> std::vector<Box> {
  using std::max;
  using std::min;

  std::vector<Box> boxes{};
  for (std::size_t p = 0; p < nominal.patches.size(); ++p) {
    const auto &np{nominal.patches.at(p)};
    const auto &ap{actual.patches.at(p)};
    Box box{nominal_box(np)};
    for (int d = 0; d < dim; ++d) {
      const CCTK_REAL band{band_fraction(int(p), d) *
                           (np.xmax[d] - np.xmin[d])};
      if (!np.faces[0][d].is_outer_boundary) {
        box.lo(d) = min(ap.xmin[d], np.xmin[d] - band);
      }
      if (!np.faces[1][d].is_outer_boundary) {
        box.hi(d) = max(ap.xmax[d], np.xmax[d] + band);
      }
    }
    boxes.push_back(box);
  }
  return boxes;
}

inline auto sampling_boxes(const PatchSystem &nominal,
                           const PatchSystem &actual) -> std::vector<Box> {
  return sampling_boxes(nominal, actual, [](int, int) { return 0.1; });
}

/**
 * Band fraction for systems of a central cube (patch 0) and shells whose
 * radial coordinate c runs from r0 to r1: below c = -1 the band stays within
 * half of r0 so the shell map cannot reach the origin.
 */
inline auto cube_shell_band(CCTK_REAL r0, CCTK_REAL r1) {
  return [r0, r1](int p, int d) {
    return p != 0 && d == 2 ? std::min(0.1, 0.25 * r0 / (r1 - r0)) : 0.1;
  };
}

/**
 * The overlap band must extend each patch at the spacing of its interior, so
 * the grid with overlap has the same cell size as the nominal grid.
 */
inline auto check_spacing(const char *what, const PatchSystem &nominal,
                          const PatchSystem &actual) -> bool {
  bool all_pass{true};
  for (std::size_t p = 0; p < nominal.patches.size(); ++p) {
    const auto &np{nominal.patches.at(p)};
    const auto &ap{actual.patches.at(p)};
    for (int d = 0; d < dim; ++d) {
      const CCTK_REAL h_nominal{(np.xmax[d] - np.xmin[d]) / np.ncells[d]};
      const CCTK_REAL h_actual{(ap.xmax[d] - ap.xmin[d]) / ap.ncells[d]};
      if (!near(h_actual, h_nominal, h_nominal)) {
        CCTK_VINFO("%s: grid spacing check \033[1;31mFAILED\033[0m on patch "
                   "%i, direction %i: %.16e with overlap, %.16e without",
                   what, int(p), d, h_actual, h_nominal);
        all_pass = false;
      }
    }
  }
  return all_pass;
}

/**
 * Random direction from angles drawn uniformly in theta and phi (not uniform on
 * the sphere, which the checks do not need).
 */
inline auto random_direction(engine_t &engine) -> svec_t {
  std::uniform_real_distribution<CCTK_REAL> theta_dist{0.0, M_PI};
  std::uniform_real_distribution<CCTK_REAL> phi_dist{0.0, 2.0 * M_PI};
  const CCTK_REAL theta{theta_dist(engine)};
  const CCTK_REAL phi{phi_dist(engine)};
  return svec_t{std::sin(theta) * std::cos(phi),
                std::sin(theta) * std::sin(phi), std::cos(theta)};
}

/**
 * Global point of an equiangular shell patch with axis n and angular axes A
 * and B: the local angular coordinates are angles in units of pi/4, and the
 * radius is linear in c between r0 (c = -1) and r1 (c = 1).
 */
inline auto equiangular_shell_point(const svec_t &n, const svec_t &A,
                                    const svec_t &B, const svec_t &l,
                                    CCTK_REAL r0, CCTK_REAL r1) -> svec_t {
  const CCTK_REAL ta{std::tan(M_PI / 4 * l(0))};
  const CCTK_REAL tb{std::tan(M_PI / 4 * l(1))};
  const CCTK_REAL radius{((1 - l(2)) * r0 + (1 + l(2)) * r1) / 2};
  const CCTK_REAL s{radius / std::sqrt(1 + ta * ta + tb * tb)};
  svec_t g{0.0, 0.0, 0.0};
  for (int d = 0; d < dim; ++d) {
    g(d) = s * (n(d) + ta * A(d) + tb * B(d));
  }
  return g;
}

/**
 * Round-trips global -> local -> global for points drawn by sample_global.
 */
template <typename Sample, typename L2G, typename G2L>
auto check_global_roundtrips(const char *what, std::size_t repetitions,
                             CCTK_REAL length, const Sample &sample_global,
                             const L2G &l2g, const G2L &g2l) -> bool {
  bool all_pass{true};
  for (std::size_t rep = 0; rep < repetitions; ++rep) {
    const svec_t g{sample_global()};
    const auto l{g2l(g)};
    const svec_t g_f{l2g(std::get<0>(l), std::get<1>(l))};
    if (!near(g_f, g, length)) {
      CCTK_VINFO("%s: global round trip \033[1;31mFAILED\033[0m. Expected "
                 "(%.16f, %.16f, %.16f) but got (%.16f, %.16f, %.16f)",
                 what, g(0), g(1), g(2), g_f(0), g_f(1), g_f(2));
      all_pass = false;
    }
  }
  return all_pass;
}

/**
 * Checks the analytic Jacobian J and its derivative dJ against central
 * differences of local2global, using J.M = I and dJ(i)(j)/dlocal_m =
 * dJ(i)(j,k).M(k,m), with M(k,m) = dglobal_k/dlocal_m. These need no matrix
 * inverse.
 */
template <typename L2G, typename D2, typename Sample, typename Step>
auto check_jacobians(const char *what, int npatches, std::size_t repetitions,
                     CCTK_REAL length, const L2G &l2g, const D2 &d2,
                     const Sample &sample_local, const Step &step_size)
    -> bool {
  using std::abs;
  using std::max;
  using std::pow;

  const CCTK_REAL eps{std::numeric_limits<CCTK_REAL>::epsilon()};
  const CCTK_REAL h{pow(eps, CCTK_REAL{1} / 3)};
  const CCTK_REAL tol{CCTK_REAL{1000} * pow(eps, CCTK_REAL{2} / 3)};

  const auto close{[&](CCTK_REAL x, CCTK_REAL y) {
    return abs(x - y) <= tol + tol * max(abs(x), abs(y));
  }};

  bool all_pass{true};
  std::size_t checks{0};

  for (int p = 0; p < npatches; ++p) {
    for (std::size_t rep = 0; rep < repetitions; ++rep) {
      const svec_t l0{sample_local(p)};

      const auto base{d2(p, l0)};
      const auto &J0{std::get<1>(base)};
      const auto &dJ0{std::get<2>(base)};
      const svec_t g0{l2g(p, l0)};

      ++checks;

      if (!near(std::get<0>(base), g0, length)) {
        CCTK_VINFO("%s: d2local_dglobal2 and local2global disagree "
                   "\033[1;31mFAILED\033[0m on patch %i, local (%.16f, %.16f, "
                   "%.16f)",
                   what, p, l0(0), l0(1), l0(2));
        all_pass = false;
      }

      for (int m = 0; m < dim; ++m) {
        svec_t lp{l0}, lm{l0};
        const CCTK_REAL step{h * step_size(p, l0, g0, m)};
        lp(m) += step;
        lm(m) -= step;
        // Use the represented step so the rounding of l0 +/- step cancels.
        const CCTK_REAL two_h{lp(m) - lm(m)};

        const svec_t gp{l2g(p, lp)};
        const svec_t gm{l2g(p, lm)};
        const auto base_p{d2(p, lp)};
        const auto base_m{d2(p, lm)};
        const auto &Jp{std::get<1>(base_p)};
        const auto &Jm{std::get<1>(base_m)};

        CCTK_REAL M[dim];
        for (int k = 0; k < dim; ++k) {
          M[k] = (gp(k) - gm(k)) / two_h;
        }

        for (int i = 0; i < dim; ++i) {
          CCTK_REAL jm{0};
          for (int k = 0; k < dim; ++k) {
            jm += J0(i)(k) * M[k];
          }
          const CCTK_REAL expected{i == m ? CCTK_REAL{1} : CCTK_REAL{0}};
          if (!close(jm, expected)) {
            CCTK_VINFO("%s: Jacobian J.M = I check \033[1;31mFAILED\033[0m on "
                       "patch %i, local (%.16f, %.16f, %.16f), entry (%i,%i): "
                       "got %.16e, expected %.16e",
                       what, p, l0(0), l0(1), l0(2), i, m, jm, expected);
            all_pass = false;
          }
        }

        for (int i = 0; i < dim; ++i) {
          for (int j = 0; j < dim; ++j) {
            const CCTK_REAL fd{(Jp(i)(j) - Jm(i)(j)) / two_h};
            CCTK_REAL analytic{0};
            for (int k = 0; k < dim; ++k) {
              analytic += dJ0(i)(j, k) * M[k];
            }
            if (!close(fd, analytic)) {
              CCTK_VINFO("%s: Jacobian derivative dJ check \033[1;31mFAILED"
                         "\033[0m on patch %i, local (%.16f, %.16f, %.16f), "
                         "entry (%i,%i,%i): FD %.16e, analytic %.16e",
                         what, p, l0(0), l0(1), l0(2), i, j, m, fd, analytic);
              all_pass = false;
            }
          }
        }
      }
    }
  }

  if (checks == 0) {
    CCTK_VINFO("%s: Jacobian FD check exercised no samples "
               "\033[1;31m(vacuous)\033[0m",
               what);
    all_pass = false;
  }

  return all_pass;
}

/**
 * Round-trips local -> global -> local over the sampling boxes. Every sample
 * must return to the same global point, with a local coordinate inside the
 * owner's nominal box. A sample strictly inside its own nominal box must come
 * back unchanged; a sample beyond exactly one interpatch face must be owned by
 * the neighbour that the patch's face list names.
 */
template <typename L2G, typename G2L>
auto check_local_roundtrips(const char *what, const PatchSystem &nominal,
                            const std::vector<Box> &boxes,
                            std::size_t repetitions, engine_t &engine,
                            CCTK_REAL length, const L2G &l2g, const G2L &g2l)
    -> bool {
  using std::abs;
  using std::max;

  const CCTK_REAL tol{std::sqrt(std::numeric_limits<CCTK_REAL>::epsilon())};
  // Samples this close to a nominal face are tied between two owners.
  constexpr CCTK_REAL tie_fraction{1.0e-6};

  const int npatches{static_cast<int>(nominal.patches.size())};
  bool all_pass{true};
  std::size_t inside_hits{0};
  std::size_t face_hits{0};
  bool has_interpatch_face{false};

  for (int p = 0; p < npatches; ++p) {
    const auto &patch{nominal.patches.at(p)};
    const Box own{nominal_box(patch)};

    for (int d = 0; d < dim; ++d) {
      for (int s = 0; s < 2; ++s) {
        has_interpatch_face =
            has_interpatch_face || !patch.faces[s][d].is_outer_boundary;
      }
    }

    for (std::size_t rep = 0; rep < repetitions; ++rep) {
      const svec_t l{sample(engine, boxes.at(p))};
      const svec_t g{l2g(p, l)};
      const auto owner_local{g2l(g)};
      const int q{std::get<0>(owner_local)};
      const svec_t lq{std::get<1>(owner_local)};

      bool passed{0 <= q && q < npatches};
      if (passed) {
        passed = near(l2g(q, lq), g, length);

        const Box owner_box{nominal_box(nominal.patches.at(q))};
        for (int d = 0; d < dim; ++d) {
          const CCTK_REAL slack{tol * (owner_box.hi(d) - owner_box.lo(d))};
          passed = passed && lq(d) >= owner_box.lo(d) - slack &&
                   lq(d) <= owner_box.hi(d) + slack;
        }
      }

      int n_out{0};
      int out_dim{-1};
      int out_side{-1};
      bool tied{false};
      for (int d = 0; d < dim; ++d) {
        const CCTK_REAL margin{tie_fraction * (own.hi(d) - own.lo(d))};
        tied = tied || abs(l(d) - own.lo(d)) < margin ||
               abs(l(d) - own.hi(d)) < margin;
        if (l(d) < own.lo(d)) {
          ++n_out;
          out_dim = d;
          out_side = 0;
        } else if (l(d) > own.hi(d)) {
          ++n_out;
          out_dim = d;
          out_side = 1;
        }
      }

      int expected_owner{-1};
      if (passed && !tied && n_out == 0) {
        ++inside_hits;
        expected_owner = p;
        CCTK_REAL local_scale{0};
        for (int d = 0; d < dim; ++d) {
          local_scale = max(local_scale, own.hi(d) - own.lo(d));
        }
        passed = q == p && near(lq, l, local_scale);
      } else if (passed && !tied && n_out == 1) {
        ++face_hits;
        expected_owner = patch.faces[out_side][out_dim].other_patch;
        passed = q == expected_owner;
      }

      if (!passed) {
        CCTK_VINFO("%s: local round trip \033[1;31mFAILED\033[0m. Patch %i "
                   "local (%.16f, %.16f, %.16f) -> global (%.16f, %.16f, "
                   "%.16f) -> patch %i local (%.16f, %.16f, %.16f); expected "
                   "owner %i",
                   what, p, l(0), l(1), l(2), g(0), g(1), g(2), q, lq(0), lq(1),
                   lq(2), expected_owner);
        all_pass = false;
      }
    }
  }

  if (inside_hits == 0) {
    CCTK_VINFO("%s: local round trip exercised no interior samples "
               "\033[1;31m(vacuous)\033[0m",
               what);
    all_pass = false;
  }
  if (has_interpatch_face && face_hits == 0) {
    CCTK_VINFO("%s: local round trip exercised no overlap-band samples "
               "\033[1;31m(vacuous)\033[0m",
               what);
    all_pass = false;
  }

  return all_pass;
}

/**
 * Checks local2global on spherical shell patches against a closed form in the
 * frame (n, A, B): n is the patch's own axis, A and B the axes of the
 * neighbours across its upper a and b faces. The frame comes from the patch
 * names and the face lists, not from the map, so a map that disagrees with the
 * connectivity, the orientation or the parametrisation fails. Points are the
 * face centre, edge midpoints and corners at c = -1, 0, 1, then random samples.
 */
template <typename L2G, typename Axis, typename Expected>
auto check_shell_map(const char *what, const PatchSystem &nominal,
                     const std::vector<int> &shells,
                     const std::vector<Box> &boxes, std::size_t repetitions,
                     engine_t &engine, CCTK_REAL length, const L2G &l2g,
                     const Axis &axis, const Expected &expected) -> bool {
  bool all_pass{true};

  for (const int p : shells) {
    const auto &faces{nominal.patches.at(p).faces};

    bool frame_ok{true};
    for (int d = 0; d < 2; ++d) {
      frame_ok = frame_ok && !faces[0][d].is_outer_boundary &&
                 !faces[1][d].is_outer_boundary;
    }
    if (!frame_ok) {
      CCTK_VINFO("%s: shell patch %i has an outer-boundary angular face "
                 "\033[1;31mFAILED\033[0m",
                 what, p);
      all_pass = false;
      continue;
    }

    const svec_t n{axis(p)};
    const svec_t A{axis(faces[1][0].other_patch)};
    const svec_t B{axis(faces[1][1].other_patch)};
    const svec_t A_lo{axis(faces[0][0].other_patch)};
    const svec_t B_lo{axis(faces[0][1].other_patch)};

    frame_ok = near(dot(n, A), 0.0, 1.0) && near(dot(n, B), 0.0, 1.0) &&
               near(dot(A, B), 0.0, 1.0) && near(dot(A, A_lo), -1.0, 1.0) &&
               near(dot(B, B_lo), -1.0, 1.0);
    if (!frame_ok) {
      CCTK_VINFO("%s: shell patch %i face list does not form an orthonormal "
                 "frame with opposite lower and upper neighbours "
                 "\033[1;31mFAILED\033[0m",
                 what, p);
      all_pass = false;
      continue;
    }

    const auto check{[&](const svec_t &l) {
      const svec_t got{l2g(p, l)};
      const svec_t want{expected(n, A, B, l)};
      if (!near(got, want, length)) {
        CCTK_VINFO("%s: closed-form map check \033[1;31mFAILED\033[0m on "
                   "patch %i, local (%.16f, %.16f, %.16f): got (%.16f, %.16f, "
                   "%.16f), expected (%.16f, %.16f, %.16f)",
                   what, p, l(0), l(1), l(2), got(0), got(1), got(2), want(0),
                   want(1), want(2));
        all_pass = false;
      }
    }};

    for (int ia = -1; ia <= 1; ++ia) {
      for (int ib = -1; ib <= 1; ++ib) {
        for (int ic = -1; ic <= 1; ++ic) {
          check(svec_t{CCTK_REAL(ia), CCTK_REAL(ib), CCTK_REAL(ic)});
        }
      }
    }

    for (std::size_t rep = 0; rep < repetitions; ++rep) {
      check(sample(engine, boxes.at(p)));
    }
  }

  return all_pass;
}

/**
 * On an equiangular shell patch, the angle between the global points of two
 * samples on a centre line (b = 0 or a = 0) at the same c is pi/4 times their
 * separation in the local angular coordinate, and both lie at the same radius.
 * An equidistant (gnomonic) map fails this away from the patch centre.
 */
template <typename L2G>
auto check_equiangular(const char *what, const std::vector<int> &shells,
                       const std::vector<Box> &boxes, std::size_t repetitions,
                       engine_t &engine, CCTK_REAL length, const L2G &l2g)
    -> bool {
  using std::abs;
  using std::atan2;

  bool all_pass{true};

  for (const int p : shells) {
    const Box &box{boxes.at(p)};
    std::uniform_real_distribution<CCTK_REAL> c_dist{-1.0, 1.0};

    for (int d = 0; d < 2; ++d) {
      std::uniform_real_distribution<CCTK_REAL> ang_dist{box.lo(d), box.hi(d)};

      for (std::size_t rep = 0; rep < repetitions; ++rep) {
        svec_t l1{0.0, 0.0, c_dist(engine)};
        svec_t l2{l1};
        l1(d) = ang_dist(engine);
        l2(d) = ang_dist(engine);

        const svec_t g1{l2g(p, l1)};
        const svec_t g2{l2g(p, l2)};
        const svec_t cross{g1(1) * g2(2) - g1(2) * g2(1),
                           g1(2) * g2(0) - g1(0) * g2(2),
                           g1(0) * g2(1) - g1(1) * g2(0)};
        const CCTK_REAL angle{atan2(norm(cross), dot(g1, g2))};
        const CCTK_REAL want{M_PI / 4 * abs(l1(d) - l2(d))};

        if (!near(angle, want, CCTK_REAL{1}) ||
            !near(norm(g1), norm(g2), length)) {
          CCTK_VINFO("%s: equiangular check \033[1;31mFAILED\033[0m on patch "
                     "%i, local %c = %.16f and %.16f at c = %.16f: angle "
                     "%.16e, expected %.16e; radii %.16e and %.16e",
                     what, p, d == 0 ? 'a' : 'b', l1(d), l2(d), l1(2), angle,
                     want, norm(g1), norm(g2));
          all_pass = false;
        }
      }
    }
  }

  return all_pass;
}

/**
 * Unit vector along the axis of a shell patch numbered +x, -x, +y, -y, +z, -z
 * from first_shell on.
 */
inline auto shell_axis(int patch, int first_shell) -> svec_t {
  svec_t axis{0.0, 0.0, 0.0};
  const int k{patch - first_shell};
  if (0 <= k && k < 2 * dim) {
    axis(k / 2) = k % 2 == 0 ? 1.0 : -1.0;
  }
  return axis;
}

} // namespace CapyrX::MultiPatch::UnitTests

#endif // CAPYRX_MULTIPATCH_UNIT_TESTS_HXX
