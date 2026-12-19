#pragma once

#include <cstddef>
#include <span>

#include "tcaf/core/MeshSpec.hpp"

namespace tcaf {

    class FluxScheme {
    public:
        virtual ~FluxScheme() = default;

        /*===============================================================================================*
         *   -- Input Parameters:                                                                        *
         *                                                                                               *
         *       - W    : Primitive variables depicting primitive cell states. Ghost grid = nghost.      *
         *                Dimension = (N + 2 * nghost) x NVAR. j-th cell has cell index = j + nghost.    *
         *                [RHO, AX0_VEL, AX1_VEL, PRES]                                                  *
         *                AX0_VEL = normal velocity                                                      *
         *                                                                                               *
         *       - mesh : MeshSpec struct's instance. The swept axis as the 1D kernel sees it, ghost     *
         *                cells included. One MeshSpec serves every whole row (axis-0 sweep) or every    *
         *                whole column (axis-1 sweep) of the sweep. only W changes from one row or       *
         *                column to the next.                                                            *
         *                                                                                               *
         *       - dt   : Time step. Godunov does not require it. MUSCL-Hancock, Harten's TVD requires   *
         *                the time step.                                                                 *
         *                                                                                               *
         *   -- Output:                                                                                  *
         *                                                                                               *
         *       - F    : Flux at the physical faces. (j = 0, 1, ..., N). Dimension = (N + 1) x NVAR.    *
         *                F is flux per unit area; AX0_MOM = normal momentum flux.                       *
         *                [DENS, AX0_MOM, AX1_MOM, ENERGY]                                               *
         *                                                                                               *
         *===============================================================================================*/

        virtual void computeFaceFluxes(std::span<const double> W, const MeshSpec& mesh, double dt,
                                       std::span<double> F) = 0;

        /*==================================================================================================*
         *                                     -- getRequiredGhosts --                                      *
         *                                                                                                  *
         *   Ghost cells this Flux scheme's stencil reads on each side of the physical range: what it       *
         *   NEEDS (Godunov 1, MUSCL-Hancock 2, Harten TVD 2 etc).                                          *
         *                                                                                                  *
         *==================================================================================================*/

        virtual std::size_t getRequiredGhosts() const = 0;
    };
}