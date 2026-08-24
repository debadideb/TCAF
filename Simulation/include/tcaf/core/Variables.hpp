#pragma once

namespace tcaf {
    inline constexpr int NVAR = 3;

    enum Conserved { DENS, MOM, ENERGY, N_CONSERVED };
    enum Primitive { RHO, VEL, PRES, N_PRIMITIVE };

    static_assert(N_CONSERVED == NVAR, "Conserved enum is out of sync with NVAR");
    static_assert(N_PRIMITIVE == NVAR, "Primitive enum is out of sync with NVAR");

} // namespace tcaf
