#pragma once

namespace tcaf {
    inline constexpr int NVAR = 4;

    enum Conserved { DENS, AX0_MOM, AX1_MOM, ENERGY, N_CONSERVED };
    enum Primitive { RHO, AX0_VEL, AX1_VEL, PRES, N_PRIMITIVE };

    static_assert(N_CONSERVED == NVAR, "Conserved enum is out of sync with NVAR");
    static_assert(N_PRIMITIVE == NVAR, "Primitive enum is out of sync with NVAR");

} // namespace tcaf
