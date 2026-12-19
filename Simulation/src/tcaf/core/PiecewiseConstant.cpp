#include "tcaf/core/PiecewiseConstant.hpp"

#include <cassert>
#include <cstddef>

#include "tcaf/core/Variables.hpp"

std::size_t tcaf::PiecewiseConstant::getRequiredGhosts() const {
    return requiredGhosts_;
}

void tcaf::PiecewiseConstant::computeFaceStates(std::span<const double> W, const MeshSpec& mesh,
                                                std::span<double> WL, std::span<double> WR) const {

    const std::size_t nPhysical = mesh.nphysical;
    const std::size_t nGhost = mesh.nghost;

    assert(requiredGhosts_ <= nGhost &&
           "Required ghost cells for the current reconstruction scheme exceeds the available ghost cells");

    assert(W.size() == ((nPhysical + 2 * nGhost) * NVAR) &&
           "Primitive variable array mismatches the total available physical grid cells + ghosts");

    assert(mesh.cell_widths.size() == (nPhysical + 2 * nGhost) &&
           "Mesh width for this axis does not match the Mesh Specification which is nPhysical + 2 * nghost");

    assert((WL.size() == (nPhysical + 1) * NVAR && WR.size() == (nPhysical + 1) * NVAR) &&
           "Right and left Face states array length is out of bounds");

    /*============================================================================================*
     *  -- Flat index used in the loop below                                                      *
     *                                                                                            *
     *  W holds one whole row (axis-0 sweep) or column (axis-1 sweep) of cells, already copied    *
     *  out of the 2D grid by the sweep driver. So the first flattening, c = i + ax0NTotal * j    *
     *  (Grid.hpp), is already done: here a cell is just its slot number along the row/column.    *
     *                                                                                            *
     *  - Which slot face j uses:  WL reads cell slot  j + nghost - 1   (left of the face)        *
     *                             WR reads cell slot  j + nghost       (right of the face)       *
     *                             both write face slot j                                         *
     *                                                                                            *
     *  - Second flattening:  (slot, variable k)  ->  position                                    *
     *        position = slot * NVAR + k,      k = 0 ... NVAR - 1                                 *
     *    Each slot holds RHO, AX0_VEL, AX1_VEL, PRES side by side.                               *
     *                                                                                            *
     *  - Example: nghost = 2, NVAR = 4, face j = 1                                               *
     *        WL positions 4 ... 7   <-   W positions  8 ... 11   (cell slot 2)                   *
     *        WR positions 4 ... 7   <-   W positions 12 ... 15   (cell slot 3)                   *
     *============================================================================================*/

    for (std::size_t j = 0; j <= nPhysical; ++j) {
        for (std::size_t k = 0; k < NVAR; ++k) {

            WL[j * NVAR + k] = W[(j + nGhost - 1) * NVAR + k];
            WR[j * NVAR + k] = W[(j + nGhost) * NVAR + k];
        }
    }
}
