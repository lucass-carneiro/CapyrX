#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <loop_device.hxx>
#include <global_derivatives.hxx>

#include <array>
#include <cmath>
#include <limits>

namespace CapyrX::TestMultiPatch {

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
standing_wave(CCTK_REAL A, CCTK_REAL kx, CCTK_REAL ky, CCTK_REAL kz,
              CCTK_REAL t, CCTK_REAL x, CCTK_REAL y,
              CCTK_REAL z) noexcept -> CCTK_REAL {
  using std::cos, std::sin, std::sqrt;

  const auto pi{acos(-1.0)};
  const auto omega{sqrt(kx * kx + ky * ky + kz * kz)};

  return A * cos(2 * pi * omega * t) * cos(2 * pi * kx * x) *
         cos(2 * pi * ky * y) * cos(2 * pi * kz * z);
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
standing_wave_dx(CCTK_REAL A, CCTK_REAL kx, CCTK_REAL ky, CCTK_REAL kz,
                 CCTK_REAL t, CCTK_REAL x, CCTK_REAL y,
                 CCTK_REAL z) noexcept -> CCTK_REAL {
  using std::cos, std::sin, std::sqrt;

  const auto pi{acos(-1.0)};
  const auto omega{sqrt(kx * kx + ky * ky + kz * kz)};

  return -2 * A * kx * pi * cos(2 * omega * pi * t) * cos(2 * ky * pi * y) *
         cos(2 * kz * pi * z) * sin(2 * kx * pi * x);
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
standing_wave_dy(CCTK_REAL A, CCTK_REAL kx, CCTK_REAL ky, CCTK_REAL kz,
                 CCTK_REAL t, CCTK_REAL x, CCTK_REAL y,
                 CCTK_REAL z) noexcept -> CCTK_REAL {
  using std::cos, std::sin, std::sqrt;

  const auto pi{acos(-1.0)};
  const auto omega{sqrt(kx * kx + ky * ky + kz * kz)};

  return -2 * A * ky * pi * cos(2 * omega * pi * t) * cos(2 * kx * pi * x) *
         cos(2 * kz * pi * z) * sin(2 * ky * pi * y);
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
standing_wave_dz(CCTK_REAL A, CCTK_REAL kx, CCTK_REAL ky, CCTK_REAL kz,
                 CCTK_REAL t, CCTK_REAL x, CCTK_REAL y,
                 CCTK_REAL z) noexcept -> CCTK_REAL {
  using std::cos, std::sin, std::sqrt;

  const auto pi{acos(-1.0)};
  const auto omega{sqrt(kx * kx + ky * ky + kz * kz)};

  return -2 * A * kz * pi * cos(2 * omega * pi * t) * cos(2 * kx * pi * x) *
         cos(2 * ky * pi * y) * sin(2 * kz * pi * z);
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
standing_wave_dx2(CCTK_REAL A, CCTK_REAL kx, CCTK_REAL ky, CCTK_REAL kz,
                  CCTK_REAL t, CCTK_REAL x, CCTK_REAL y,
                  CCTK_REAL z) noexcept -> CCTK_REAL {
  using std::cos, std::sin, std::sqrt;

  const auto pi{acos(-1.0)};
  const auto omega{sqrt(kx * kx + ky * ky + kz * kz)};

  return -4 * A * kx * kx * pi * pi * cos(2 * omega * pi * t) *
         cos(2 * kx * pi * x) * cos(2 * ky * pi * y) * cos(2 * kz * pi * z);
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
standing_wave_dy2(CCTK_REAL A, CCTK_REAL kx, CCTK_REAL ky, CCTK_REAL kz,
                  CCTK_REAL t, CCTK_REAL x, CCTK_REAL y,
                  CCTK_REAL z) noexcept -> CCTK_REAL {
  using std::cos, std::sin, std::sqrt;

  const auto pi{acos(-1.0)};
  const auto omega{sqrt(kx * kx + ky * ky + kz * kz)};

  return -4 * A * ky * ky * pi * pi * cos(2 * omega * pi * t) *
         cos(2 * kx * pi * x) * cos(2 * ky * pi * y) * cos(2 * kz * pi * z);
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
standing_wave_dz2(CCTK_REAL A, CCTK_REAL kx, CCTK_REAL ky, CCTK_REAL kz,
                  CCTK_REAL t, CCTK_REAL x, CCTK_REAL y,
                  CCTK_REAL z) noexcept -> CCTK_REAL {
  using std::cos, std::sin, std::sqrt;

  const auto pi{acos(-1.0)};
  const auto omega{sqrt(kx * kx + ky * ky + kz * kz)};

  return -4 * A * kz * kz * pi * pi * cos(2 * omega * pi * t) *
         cos(2 * kx * pi * x) * cos(2 * ky * pi * y) * cos(2 * kz * pi * z);
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
standing_wave_dxy(CCTK_REAL A, CCTK_REAL kx, CCTK_REAL ky, CCTK_REAL kz,
                  CCTK_REAL t, CCTK_REAL x, CCTK_REAL y,
                  CCTK_REAL z) noexcept -> CCTK_REAL {
  using std::cos, std::sin, std::sqrt;

  const auto pi{acos(-1.0)};
  const auto omega{sqrt(kx * kx + ky * ky + kz * kz)};

  return 4 * A * kx * ky * pi * pi * cos(2 * omega * pi * t) *
         cos(2 * kz * pi * z) * sin(2 * kx * pi * x) * sin(2 * ky * pi * y);
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
standing_wave_dxz(CCTK_REAL A, CCTK_REAL kx, CCTK_REAL ky, CCTK_REAL kz,
                  CCTK_REAL t, CCTK_REAL x, CCTK_REAL y,
                  CCTK_REAL z) noexcept -> CCTK_REAL {
  using std::cos, std::sin, std::sqrt;

  const auto pi{acos(-1.0)};
  const auto omega{sqrt(kx * kx + ky * ky + kz * kz)};

  return 4 * A * kx * kz * pi * pi * cos(2 * omega * pi * t) *
         cos(2 * ky * pi * y) * sin(2 * kx * pi * x) * sin(2 * kz * pi * z);
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
standing_wave_dyz(CCTK_REAL A, CCTK_REAL kx, CCTK_REAL ky, CCTK_REAL kz,
                  CCTK_REAL t, CCTK_REAL x, CCTK_REAL y,
                  CCTK_REAL z) noexcept -> CCTK_REAL {
  using std::cos, std::sin, std::sqrt;

  const auto pi{acos(-1.0)};
  const auto omega{sqrt(kx * kx + ky * ky + kz * kz)};

  return 4 * A * ky * kz * pi * pi * cos(2 * omega * pi * t) *
         cos(2 * kx * pi * x) * sin(2 * ky * pi * y) * sin(2 * kz * pi * z);
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
parabola(CCTK_REAL x, CCTK_REAL y, CCTK_REAL z) -> CCTK_REAL {
  return x * x + y * y + z * z;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
parabola_dx(CCTK_REAL x, CCTK_REAL, CCTK_REAL) -> CCTK_REAL {
  return 2.0 * x;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
parabola_dy(CCTK_REAL, CCTK_REAL y, CCTK_REAL) -> CCTK_REAL {
  return 2.0 * y;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
parabola_dz(CCTK_REAL, CCTK_REAL, CCTK_REAL z) -> CCTK_REAL {
  return 2.0 * z;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
parabola_dx2(CCTK_REAL, CCTK_REAL, CCTK_REAL) -> CCTK_REAL {
  return 2.0;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
parabola_dy2(CCTK_REAL, CCTK_REAL, CCTK_REAL) -> CCTK_REAL {
  return 2.0;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
parabola_dz2(CCTK_REAL, CCTK_REAL, CCTK_REAL) -> CCTK_REAL {
  return 2.0;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
parabola_dxy(CCTK_REAL, CCTK_REAL, CCTK_REAL) -> CCTK_REAL {
  return 0.0;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
parabola_dxz(CCTK_REAL, CCTK_REAL, CCTK_REAL) -> CCTK_REAL {
  return 0.0;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
parabola_dyz(CCTK_REAL, CCTK_REAL, CCTK_REAL) -> CCTK_REAL {
  return 0.0;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
    CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
    c4o_1_0_0(const Loop::PointDesc &p,
              const Loop::GF3D2<const CCTK_REAL> &gf) noexcept -> CCTK_REAL {
  const auto num{gf(-2 * p.DI[0] + p.I) - 8 * gf(-p.DI[0] + p.I) +
                 8 * gf(p.DI[0] + p.I) - gf(2 * p.DI[0] + p.I)};
  const auto den{1.0 / (12 * p.DX[0])};
  return num * den;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
c4o_0_1_0(const Loop::PointDesc &p,
          const Loop::GF3D2<const CCTK_REAL> &gf) noexcept -> CCTK_REAL {
  const auto num{gf(-2 * p.DI[1] + p.I) - 8 * gf(-p.DI[1] + p.I) +
                 8 * gf(p.DI[1] + p.I) - gf(2 * p.DI[1] + p.I)};
  const auto den{1.0 / (12 * p.DX[1])};
  return num * den;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
c4o_0_0_1(const Loop::PointDesc &p,
          const Loop::GF3D2<const CCTK_REAL> &gf) noexcept -> CCTK_REAL {
  const auto num{gf(-2 * p.DI[2] + p.I) - 8 * gf(-p.DI[2] + p.I) +
                 8 * gf(p.DI[2] + p.I) - gf(2 * p.DI[2] + p.I)};
  const auto den{1.0 / (12 * p.DX[2])};
  return num * den;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
c4o_2_0_0(const Loop::PointDesc &p,
          const Loop::GF3D2<const CCTK_REAL> &gf) noexcept -> CCTK_REAL {
  const auto num{-30 * gf(p.I) - gf(-2 * p.DI[0] + p.I) +
                 16 * gf(-p.DI[0] + p.I) + 16 * gf(p.DI[0] + p.I) -
                 gf(2 * p.DI[0] + p.I)};
  const auto den{1.0 / (12 * (p.DX[0] * p.DX[0]))};
  return num * den;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
c4o_1_1_0(const Loop::PointDesc &p,
          const Loop::GF3D2<const CCTK_REAL> &gf) noexcept -> CCTK_REAL {
  const auto num{
      gf(-2 * p.DI[0] - 2 * p.DI[1] + p.I) -
      8 * gf(-p.DI[0] - 2 * p.DI[1] + p.I) +
      8 * gf(p.DI[0] - 2 * p.DI[1] + p.I) -
      gf(2 * p.DI[0] - 2 * p.DI[1] + p.I) -
      8 * gf(-2 * p.DI[0] - p.DI[1] + p.I) + 64 * gf(-p.DI[0] - p.DI[1] + p.I) -
      64 * gf(p.DI[0] - p.DI[1] + p.I) + 8 * gf(2 * p.DI[0] - p.DI[1] + p.I) +
      8 * gf(-2 * p.DI[0] + p.DI[1] + p.I) - 64 * gf(-p.DI[0] + p.DI[1] + p.I) +
      64 * gf(p.DI[0] + p.DI[1] + p.I) - 8 * gf(2 * p.DI[0] + p.DI[1] + p.I) -
      gf(-2 * p.DI[0] + 2 * p.DI[1] + p.I) +
      8 * gf(-p.DI[0] + 2 * p.DI[1] + p.I) -
      8 * gf(p.DI[0] + 2 * p.DI[1] + p.I) +
      gf(2 * p.DI[0] + 2 * p.DI[1] + p.I)};
  const auto den{1.0 / (144 * p.DX[0] * p.DX[1])};
  return num * den;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
c4o_1_0_1(const Loop::PointDesc &p,
          const Loop::GF3D2<const CCTK_REAL> &gf) noexcept -> CCTK_REAL {
  const auto num{
      gf(-2 * p.DI[0] - 2 * p.DI[2] + p.I) -
      8 * gf(-p.DI[0] - 2 * p.DI[2] + p.I) +
      8 * gf(p.DI[0] - 2 * p.DI[2] + p.I) -
      gf(2 * p.DI[0] - 2 * p.DI[2] + p.I) -
      8 * gf(-2 * p.DI[0] - p.DI[2] + p.I) + 64 * gf(-p.DI[0] - p.DI[2] + p.I) -
      64 * gf(p.DI[0] - p.DI[2] + p.I) + 8 * gf(2 * p.DI[0] - p.DI[2] + p.I) +
      8 * gf(-2 * p.DI[0] + p.DI[2] + p.I) - 64 * gf(-p.DI[0] + p.DI[2] + p.I) +
      64 * gf(p.DI[0] + p.DI[2] + p.I) - 8 * gf(2 * p.DI[0] + p.DI[2] + p.I) -
      gf(-2 * p.DI[0] + 2 * p.DI[2] + p.I) +
      8 * gf(-p.DI[0] + 2 * p.DI[2] + p.I) -
      8 * gf(p.DI[0] + 2 * p.DI[2] + p.I) +
      gf(2 * p.DI[0] + 2 * p.DI[2] + p.I)};
  const auto den{1.0 / (144 * p.DX[0] * p.DX[2])};
  return num * den;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
c4o_0_2_0(const Loop::PointDesc &p,
          const Loop::GF3D2<const CCTK_REAL> &gf) noexcept -> CCTK_REAL {
  const auto num{-30 * gf(p.I) - gf(-2 * p.DI[1] + p.I) +
                 16 * gf(-p.DI[1] + p.I) + 16 * gf(p.DI[1] + p.I) -
                 gf(2 * p.DI[1] + p.I)};
  const auto den{1.0 / (12 * (p.DX[1] * p.DX[1]))};
  return num * den;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
c4o_0_1_1(const Loop::PointDesc &p,
          const Loop::GF3D2<const CCTK_REAL> &gf) noexcept -> CCTK_REAL {
  const auto num{
      gf(-2 * p.DI[1] - 2 * p.DI[2] + p.I) -
      8 * gf(-p.DI[1] - 2 * p.DI[2] + p.I) +
      8 * gf(p.DI[1] - 2 * p.DI[2] + p.I) -
      gf(2 * p.DI[1] - 2 * p.DI[2] + p.I) -
      8 * gf(-2 * p.DI[1] - p.DI[2] + p.I) + 64 * gf(-p.DI[1] - p.DI[2] + p.I) -
      64 * gf(p.DI[1] - p.DI[2] + p.I) + 8 * gf(2 * p.DI[1] - p.DI[2] + p.I) +
      8 * gf(-2 * p.DI[1] + p.DI[2] + p.I) - 64 * gf(-p.DI[1] + p.DI[2] + p.I) +
      64 * gf(p.DI[1] + p.DI[2] + p.I) - 8 * gf(2 * p.DI[1] + p.DI[2] + p.I) -
      gf(-2 * p.DI[1] + 2 * p.DI[2] + p.I) +
      8 * gf(-p.DI[1] + 2 * p.DI[2] + p.I) -
      8 * gf(p.DI[1] + 2 * p.DI[2] + p.I) +
      gf(2 * p.DI[1] + 2 * p.DI[2] + p.I)};
  const auto den{1.0 / (144 * p.DX[1] * p.DX[2])};
  return num * den;
}

static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
c4o_0_0_2(const Loop::PointDesc &p,
          const Loop::GF3D2<const CCTK_REAL> &gf) noexcept -> CCTK_REAL {
  const auto num{-30 * gf(p.I) - gf(-2 * p.DI[2] + p.I) +
                 16 * gf(-p.DI[2] + p.I) + 16 * gf(p.DI[2] + p.I) -
                 gf(2 * p.DI[2] + p.I)};
  const auto den{1.0 / (12 * (p.DX[2] * p.DX[2]))};
  return num * den;
}

extern "C" void CapyrX_TestMultiPatch_write_test_data(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_CapyrX_TestMultiPatch_write_test_data;
  DECLARE_CCTK_PARAMETERS;

  const bool wave = CCTK_Equals(test_data, "standing wave");
  if (!wave && !CCTK_Equals(test_data, "parabola")) {
    CCTK_VERROR("Unknown test data type %s", test_data);
  }

  std::array<CCTK_INT, 2 * Loop::dim> is_interpatch_face{};
  if (CCTK_IsFunctionAliased("MultiPatch_GetBoundarySpecification2")) {
    MultiPatch_GetBoundarySpecification2(grid.patch, 2 * Loop::dim,
                                         is_interpatch_face.data());
  }

  grid.loop_all_device<0, 0, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        // Mark only points that interpatch SYNC must overwrite.
        bool interpatch = false;
        bool outer = false;
        for (int d = 0; d < Loop::dim; ++d) {
          if (p.NI[d] != 0) {
            const bool ip = is_interpatch_face[2 * d + (p.NI[d] > 0)];
            interpatch |= ip;
            outer |= !ip;
          }
        }
        if (interpatch && !outer) {
          u(p.I) = 1138;
          return;
        }

        const auto x = vcoordx(p.I);
        const auto y = vcoordy(p.I);
        const auto z = vcoordz(p.I);
        u(p.I) = wave ? standing_wave(A, kx, ky, kz, cctk_time, x, y, z)
                      : parabola(x, y, z);
      });
}

extern "C" void CapyrX_TestMultiPatch_compute_interp_error(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_CapyrX_TestMultiPatch_compute_interp_error;
  DECLARE_CCTK_PARAMETERS;

  if (CCTK_Equals(test_data, "standing wave")) {
    grid.loop_all_device<0, 0, 0>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          using std::fabs;

          const auto t{cctk_time};
          const auto x{vcoordx(p.I)};
          const auto y{vcoordy(p.I)};
          const auto z{vcoordz(p.I)};

          const auto interpd_u{u(p.I)};
          const auto exact_u{standing_wave(A, kx, ky, kz, t, x, y, z)};

          interp(p.I) = fabs(interpd_u - exact_u);
        });

  } else if (CCTK_Equals(test_data, "parabola")) {
    grid.loop_all_device<0, 0, 0>(grid.nghostzones,
                                  [=] CCTK_DEVICE(const Loop::PointDesc &p)
                                      CCTK_ATTRIBUTE_ALWAYS_INLINE {
                                        using std::fabs;

                                        const auto x{vcoordx(p.I)};
                                        const auto y{vcoordy(p.I)};
                                        const auto z{vcoordz(p.I)};

                                        const auto interpd_u{u(p.I)};
                                        const auto exact_u{parabola(x, y, z)};

                                        interp(p.I) = fabs(interpd_u - exact_u);
                                      });
  }
}

// Measure derivatives only where the stencil needs no prescribed outer data.
static inline auto CCTK_ATTRIBUTE_ALWAYS_INLINE CCTK_HOST CCTK_DEVICE
reads_outer_ghosts(const Loop::PointDesc &p,
                   const Loop::vect<int, Loop::dim> &lbnd,
                   const Loop::vect<int, Loop::dim> &lo,
                   const Loop::vect<int, Loop::dim> &hi) noexcept -> bool {
  for (int d = 0; d < Loop::dim; ++d) {
    const auto gI{p.I[d] + lbnd[d]};
    if (gI < lo[d] || gI >= hi[d]) {
      return true;
    }
  }
  return false;
}

extern "C" void CapyrX_TestMultiPatch_compute_deriv_error(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_CapyrX_TestMultiPatch_compute_deriv_error;
  DECLARE_CCTK_PARAMETERS;

  // Half-width of the c4o_* stencils.
  constexpr int stencil_radius = 2;

  Loop::vect<int, Loop::dim> lo, hi;
  {
    std::array<CCTK_INT, 2 * Loop::dim> is_interpatch_face{};
    if (CCTK_IsFunctionAliased("MultiPatch_GetBoundarySpecification2")) {
      MultiPatch_GetBoundarySpecification2(grid.patch, 2 * Loop::dim,
                                           is_interpatch_face.data());
    }

    for (int d = 0; d < Loop::dim; ++d) {
      lo[d] = is_interpatch_face[2 * d + 0]
                  ? -1
                  : grid.nghostzones[d] + stencil_radius;
      hi[d] = is_interpatch_face[2 * d + 1]
                  ? std::numeric_limits<int>::max()
                  : grid.gsh[d] - grid.nghostzones[d] - stencil_radius;
    }
  }

  const auto lbnd{grid.lbnd};

  if (CCTK_Equals(test_data, "standing wave")) {
    grid.loop_int_device<0, 0, 0>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          using namespace CapyrX::MultiPatch::GlobalDerivatives;

          if (reads_outer_ghosts(p, lbnd, lo, hi)) {
            dfdx(p.I) = 0;
            dfdy(p.I) = 0;
            dfdz(p.I) = 0;
            d2fdx2(p.I) = 0;
            d2fdy2(p.I) = 0;
            d2fdz2(p.I) = 0;
            d2fdxy(p.I) = 0;
            d2fdxz(p.I) = 0;
            d2fdyz(p.I) = 0;
            return;
          }

          const auto t{cctk_time};
          const auto x{vcoordx(p.I)};
          const auto y{vcoordy(p.I)};
          const auto z{vcoordz(p.I)};

          const auto true_dfdx{standing_wave_dx(A, kx, ky, kz, t, x, y, z)};
          const auto true_dfdy{standing_wave_dy(A, kx, ky, kz, t, x, y, z)};
          const auto true_dfdz{standing_wave_dz(A, kx, ky, kz, t, x, y, z)};
          const auto true_d2fdx2{standing_wave_dx2(A, kx, ky, kz, t, x, y, z)};
          const auto true_d2fdy2{standing_wave_dy2(A, kx, ky, kz, t, x, y, z)};
          const auto true_d2fdz2{standing_wave_dz2(A, kx, ky, kz, t, x, y, z)};
          const auto true_d2fdxy{standing_wave_dxy(A, kx, ky, kz, t, x, y, z)};
          const auto true_d2fdxz{standing_wave_dxz(A, kx, ky, kz, t, x, y, z)};
          const auto true_d2fdyz{standing_wave_dyz(A, kx, ky, kz, t, x, y, z)};

          const LocalFirstDerivatives ldu{c4o_1_0_0(p, u), c4o_0_1_0(p, u),
                                          c4o_0_0_1(p, u)};

          const LocalSecondDerivatives ld2u{c4o_2_0_0(p, u), c4o_1_1_0(p, u),
                                            c4o_1_0_1(p, u), c4o_0_2_0(p, u),
                                            c4o_0_1_1(p, u), c4o_0_0_2(p, u)};

          const Jacobians jac{VERTEX_JACOBIANS(p)};
          const JacobianDerivatives djac{VERTEX_DJACOBIANS(p)};

          const auto first_derivs{project_first(ldu, jac)};
          const auto second_derivs{project_second(ldu, ld2u, jac, djac)};

          dfdx(p.I) = fabs(true_dfdx - first_derivs.dx);
          dfdy(p.I) = fabs(true_dfdy - first_derivs.dy);
          dfdz(p.I) = fabs(true_dfdz - first_derivs.dz);
          d2fdx2(p.I) = fabs(true_d2fdx2 - second_derivs.dxdx);
          d2fdy2(p.I) = fabs(true_d2fdy2 - second_derivs.dydy);
          d2fdz2(p.I) = fabs(true_d2fdz2 - second_derivs.dzdz);
          d2fdxy(p.I) = fabs(true_d2fdxy - second_derivs.dxdy);
          d2fdxz(p.I) = fabs(true_d2fdxz - second_derivs.dxdz);
          d2fdyz(p.I) = fabs(true_d2fdyz - second_derivs.dydz);
        });

  } else if (CCTK_Equals(test_data, "parabola")) {
    grid.loop_int_device<0, 0, 0>(
        grid.nghostzones,
        [=] CCTK_DEVICE(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
          using namespace CapyrX::MultiPatch::GlobalDerivatives;

          if (reads_outer_ghosts(p, lbnd, lo, hi)) {
            dfdx(p.I) = 0;
            dfdy(p.I) = 0;
            dfdz(p.I) = 0;
            d2fdx2(p.I) = 0;
            d2fdy2(p.I) = 0;
            d2fdz2(p.I) = 0;
            d2fdxy(p.I) = 0;
            d2fdxz(p.I) = 0;
            d2fdyz(p.I) = 0;
            return;
          }

          const auto x{vcoordx(p.I)};
          const auto y{vcoordy(p.I)};
          const auto z{vcoordz(p.I)};

          const auto true_dfdx{parabola_dx(x, y, z)};
          const auto true_dfdy{parabola_dy(x, y, z)};
          const auto true_dfdz{parabola_dz(x, y, z)};
          const auto true_d2fdx2{parabola_dx2(x, y, z)};
          const auto true_d2fdy2{parabola_dy2(x, y, z)};
          const auto true_d2fdz2{parabola_dz2(x, y, z)};
          const auto true_d2fdxy{parabola_dxy(x, y, z)};
          const auto true_d2fdxz{parabola_dxz(x, y, z)};
          const auto true_d2fdyz{parabola_dyz(x, y, z)};

          const LocalFirstDerivatives ldu{c4o_1_0_0(p, u), c4o_0_1_0(p, u),
                                          c4o_0_0_1(p, u)};

          const LocalSecondDerivatives ld2u{c4o_2_0_0(p, u), c4o_1_1_0(p, u),
                                            c4o_1_0_1(p, u), c4o_0_2_0(p, u),
                                            c4o_0_1_1(p, u), c4o_0_0_2(p, u)};

          const Jacobians jac{VERTEX_JACOBIANS(p)};
          const JacobianDerivatives djac{VERTEX_DJACOBIANS(p)};

          const auto first_derivs{project_first(ldu, jac)};
          const auto second_derivs{project_second(ldu, ld2u, jac, djac)};

          dfdx(p.I) = fabs(true_dfdx - first_derivs.dx);
          dfdy(p.I) = fabs(true_dfdy - first_derivs.dy);
          dfdz(p.I) = fabs(true_dfdz - first_derivs.dz);
          d2fdx2(p.I) = fabs(true_d2fdx2 - second_derivs.dxdx);
          d2fdy2(p.I) = fabs(true_d2fdy2 - second_derivs.dydy);
          d2fdz2(p.I) = fabs(true_d2fdz2 - second_derivs.dzdz);
          d2fdxy(p.I) = fabs(true_d2fdxy - second_derivs.dxdy);
          d2fdxz(p.I) = fabs(true_d2fdxz - second_derivs.dxdz);
          d2fdyz(p.I) = fabs(true_d2fdyz - second_derivs.dydz);
        });
  }
}

extern "C" void CapyrX_TestMultiPatch_write_color(CCTK_ARGUMENTS) {
  DECLARE_CCTK_ARGUMENTSX_CapyrX_TestMultiPatch_write_color;
  DECLARE_CCTK_PARAMETERS;

  // Coloring is a 2 digit number. The first digit indicates the region
  // (interior, boundary, ghost, overlap band). The second digit indicates
  // the patch index. For this to hold, we need to have patch systems with 9
  // (or less) patches
  assert(cctk_npatches < 10);

  constexpr auto interior_marker = 10;
  constexpr auto boundary_marker = 20;
  constexpr auto ghost_marker = 30;
  constexpr auto overlap_marker = 40;

  // 0 is reserved for an unfilled/exterior cell, so patch indices start at 1.
  constexpr auto owner_marker = 1;

  // CapyrX_MultiPatch::patch_overlap is not this thorn's own parameter; read
  // it cross-thorn the same way CapyrX_MultiPatch itself reads
  // CarpetX::interpolation_order (see CapyrX_MultiPatch_Check_Parameters in
  // multipatch.cxx).
  const auto patch_overlap_param_ptr =
      CCTK_ParameterGet("patch_overlap", "CapyrX_MultiPatch", nullptr);
  if (patch_overlap_param_ptr == nullptr) {
    CCTK_ERROR("Unable to read parameter patch_overlap from CapyrX_MultiPatch");
  }
  const auto patch_overlap =
      *static_cast<const CCTK_INT *>(patch_overlap_param_ptr);

  // Per axis, the global-index thresholds beyond which an interior point
  // falls in the overlap band: the patch_overlap-wide slice of this patch's
  // own interior that exists purely so a neighboring patch has enough source
  // data to interpolate its ghost zone. Faces that are the true
  // physical/outer boundary (not another patch) never grow an overlap band,
  // so their threshold is set to never trigger.
  Loop::vect<int, Loop::dim> lo_threshold, hi_threshold;
  {
    std::array<CCTK_INT, 2 * Loop::dim> is_interpatch_face{};
    if (CCTK_IsFunctionAliased("MultiPatch_GetBoundarySpecification2")) {
      MultiPatch_GetBoundarySpecification2(grid.patch, 2 * Loop::dim,
                                           is_interpatch_face.data());
    }

    for (int d = 0; d < Loop::dim; ++d) {
      lo_threshold[d] = is_interpatch_face[2 * d + 0]
                            ? grid.nghostzones[d] + patch_overlap
                            : -1;
      hi_threshold[d] = is_interpatch_face[2 * d + 1]
                            ? grid.gsh[d] - grid.nghostzones[d] - patch_overlap
                            : std::numeric_limits<int>::max();
    }
  }

  const auto lbnd{grid.lbnd};

  grid.loop_int_device<0, 0, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const Loop::PointDesc &p) CCTK_ATTRIBUTE_ALWAYS_INLINE {
        bool in_overlap_band = false;
        for (int d = 0; d < Loop::dim; ++d) {
          const auto gI{p.I[d] + lbnd[d]};
          if (gI < lo_threshold[d] || gI >= hi_threshold[d]) {
            in_overlap_band = true;
            break;
          }
        }
        color(p.I) =
            (in_overlap_band ? overlap_marker : interior_marker) + p.patch;
        // Ownership marker: the patch index alone (offset by 1 so the cartesian
        // patch, index 0, is distinct from the reserved 0 of an unfilled or
        // exterior cell). Constant across every valid cell of a patch, so an
        // order>0 SYNC of a ghost from a single donor returns the donor's exact
        // integer index -- the two-digit color markers above do not.
        owner(p.I) = owner_marker + p.patch;
      });

  grid.loop_bnd_device<0, 0, 0>(grid.nghostzones,
                                [=] CCTK_DEVICE(const Loop::PointDesc &p)
                                    CCTK_ATTRIBUTE_ALWAYS_INLINE {
                                      color(p.I) = boundary_marker + p.patch;
                                      owner(p.I) = owner_marker + p.patch;
                                    });

  grid.loop_ghosts_device<0, 0, 0>(grid.nghostzones,
                                   [=] CCTK_DEVICE(const Loop::PointDesc &p)

                                       CCTK_ATTRIBUTE_ALWAYS_INLINE {
                                         color(p.I) = ghost_marker + p.patch;
                                         owner(p.I) = owner_marker + p.patch;
                                       });

  // Snapshot into color_pre before returning: the driver runs "SYNC: color"
  // immediately after this routine, which overwrites color's ghost zones via
  // interpatch interpolation. color_pre lives in a separate storage group
  // that nothing ever syncs, so it preserves exactly what color looked like
  // beforehand (in particular, ghost points still holding their own patch's
  // never-filled ghost_marker).
  grid.loop_all_device<0, 0, 0>(
      grid.nghostzones,
      [=] CCTK_DEVICE(const Loop::PointDesc &p)
          CCTK_ATTRIBUTE_ALWAYS_INLINE { color_pre(p.I) = color(p.I); });
}

// The two outer-boundary diagnostics moved to CapyrX_TestOuterBC, and
// activating that thorn is now the switch.  `run_outer_bc_tests` stays in this
// thorn because existing par files set it; without this check they would
// parse, run, and quietly produce no diagnostic output at all, which is the
// worst of the three possible outcomes.  Refuse instead, by name, with the
// line to add.
extern "C" void CapyrX_TestMultiPatch_Check_Parameters(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;

  if (run_outer_bc_tests && !CCTK_IsThornActive("CapyrX_TestOuterBC")) {
    CCTK_VERROR(
        "CapyrX_TestMultiPatch::run_outer_bc_tests is set, but thorn "
        "CapyrX_TestOuterBC is not active. The NaN-injection and smooth-field "
        "outer-boundary diagnostics, and the four grid functions they write, "
        "now live in that thorn: this thorn declares only grid functions it "
        "always writes, because CarpetX allocates a MultiFab for every "
        "DECLARED grid function and requires every one of them to be valid "
        "before it creates a refined level, so a field written only by a "
        "switched-off diagnostic aborts any run with "
        "CarpetX::max_num_levels > 1. Add CapyrX_TestOuterBC to ActiveThorns, "
        "and rename CapyrX_TestMultiPatch::{nan_injection_mode,smooth_field,"
        "smooth_sentinel} to CapyrX_TestOuterBC::... if this parameter file "
        "sets them.");
  }

  if (conv_norms) {
    const auto *const max_num_levels = static_cast<const CCTK_INT *>(
        CCTK_ParameterGet("max_num_levels", "CarpetX", nullptr));
    if (max_num_levels == nullptr) {
      CCTK_ERROR("Cannot read the parameter CarpetX::max_num_levels");
    }
    if (*max_num_levels > 1) {
      CCTK_VERROR("CarpetX::max_num_levels = %d, but "
                  "CapyrX_TestMultiPatch::conv_norms supports only a single "
                  "refinement level. Its norms count each point in the box "
                  "that owns it, which assumes that every box face is either "
                  "a patch boundary or shared with another box of the same "
                  "level; a refinement boundary is neither.",
                  int(*max_num_levels));
    }
  }
}

} // namespace CapyrX::TestMultiPatch