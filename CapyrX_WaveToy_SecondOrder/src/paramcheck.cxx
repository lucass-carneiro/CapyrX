#include <cctk.h>
#include <cctk_Arguments.h>
#include <cctk_Parameters.h>

#include <algorithm>

namespace CapyrX::WaveToy_SecondOrder {

static auto read_carpetx_int(const char *name) -> CCTK_INT {
  const auto ptr = CCTK_ParameterGet(name, "CarpetX", nullptr);
  if (ptr == nullptr) {
    CCTK_VERROR("Unable to read parameter %s from CarpetX", name);
  }
  return *static_cast<const CCTK_INT *>(ptr);
}

extern "C" void CapyrX_WaveToy_SecondOrder_ParamCheck(CCTK_ARGUMENTS) {
  DECLARE_CCTK_PARAMETERS;

  if (!add_dissipation) {
    return;
  }

  auto ghost_width = read_carpetx_int("ghost_size");
  if (ghost_width == -1) {
    ghost_width = std::min({read_carpetx_int("ghost_size_x"),
                            read_carpetx_int("ghost_size_y"),
                            read_carpetx_int("ghost_size_z")});
  }

  // The Kreiss-Oliger operator is a 7-point stencil.
  constexpr CCTK_INT required_ghost_width{3};
  if (ghost_width < required_ghost_width) {
    CCTK_VParamWarn(CCTK_THORNSTRING,
                    "add_dissipation = yes requires a CarpetX ghost width of "
                    "at least %d (got %d).",
                    int(required_ghost_width), int(ghost_width));
  }
}

} // namespace CapyrX::WaveToy_SecondOrder
