#pragma once

#include <cstddef>
#include <span>

namespace tcaf {

    /*=================================================================================================*
     *                                                                                                 *
     *  - The swept axis as the 1D kernel sees it, ghost cells included. One MeshSpec serves           *
     *    every whole row (axis-0 sweep) or every whole column (axis-1 sweep) of the sweep;            *
     *    only W changes from one row or column to the next.                                           *
     *                                                                                                 *
     *   - nphysical:    N, the physical cells on this axis                                            *
     *   - nghost:       ghost cells on each side                                                      *
     *   - cell_widths:  N + 2*nghost widths, ghost-counted like W: physical cell i at index           *
     *                   i + nghost. A non-owning view: it must not outlive the array it points        *
     *                   into.                                                                         *
     *                                                                                                 *
     *=================================================================================================*/

    struct MeshSpec {
        std::size_t nphysical;
        std::size_t nghost;
        std::span<const double> cell_widths;
    };
}