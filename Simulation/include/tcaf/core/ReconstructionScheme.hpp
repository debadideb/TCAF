#pragma once

#include <cstddef>
#include <span>

#include "tcaf/core/MeshSpec.hpp"

namespace tcaf {

    class ReconstructionScheme {
    public:
        virtual ~ReconstructionScheme() = default;

        /*==================================================================================================*
         *                                     -- computeFaceStates --                                      *
         *                                                                                                  *
         *   Works on one whole row (axis-0 sweep) or one whole column (axis-1 sweep) of cells, ghost       *
         *   cells included, and fills the two states at each of its physical faces. N = mesh.nphysical.    *
         *   Purely spatial: no dt, no time evolution (the MUSCL-Hancock half step belongs to its           *
         *   FluxScheme).                                                                                   *
         *                                                                                                  *
         *   -  INPUT W: primitive cell states in Primitive order; AX0_VEL is the velocity normal to the    *
         *      faces (making that true is the sweep's job). Ghost cells included: physical cell i          *
         *      (0 ... N-1) sits at index i + nghost. Size (N + 2*nghost)*NVAR.                             *
         *                                                                                                  *
         *   -  INPUT mesh: the swept axis. mesh.cell_widths is ghost-counted the same way as W.            *
         *                                                                                                  *
         *   -  OUTPUT WL, WR: primitive face states in Primitive order for the physical faces              *
         *      j = 0 ... N (no ghost offset). Size (N + 1)*NVAR each.                                      *
         *                                                                                                  *
         *   -  Face j is the left face of physical cell j and the right face of physical cell j-1:         *
         *         WL[j] = state just LEFT  of face j  (the right-edge value of cell j-1)                   *
         *         WR[j] = state just RIGHT of face j  (the left-edge value of cell j)                      *
         *      L and R are named by the FACE, not the cell: a cell's right-edge value goes into WL of      *
         *      its right-hand face.                                                                        *
         *                                                                                                  *
         *   -  Requires mesh.nghost >= getRequiredGhosts(). Implementations assert this and every size     *
         *      above.                                                                                      *
         *==================================================================================================*/

        virtual void computeFaceStates(std::span<const double> W, const MeshSpec& mesh, std::span<double> WL,
                                       std::span<double> WR) const = 0;

        /*==================================================================================================*
         *                                     -- getRequiredGhosts --                                      *
         *                                                                                                  *
         *   Ghost cells this reconstruction's stencil reads on each side of the physical range: what it    *
         *   NEEDS (PiecewiseConstant 1, MUSCL 2). Not Grid::getNGhost(), which is what the grid HAS.       *
         *   Fixed by the stencil, so it takes no argument.                                                 *
         *==================================================================================================*/

        virtual std::size_t getRequiredGhosts() const = 0;
    };
}