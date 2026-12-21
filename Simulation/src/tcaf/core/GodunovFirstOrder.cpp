#include "tcaf/core/GodunovFirstOrder.hpp"

#include <cassert>
#include <cstddef>
#include <span>

#include "tcaf/core/Variables.hpp"

tcaf::GodunovFirstOrder::GodunovFirstOrder(const ReconstructionScheme& reconstructionScheme,
                                           const RiemannSolver& riemannSolver, std::size_t nPhysical)
    : reconstructionScheme_(reconstructionScheme),
      riemannSolver_(riemannSolver),
      nPhysical_(nPhysical),
      WL_((nPhysical + 1) * NVAR),
      WR_((nPhysical + 1) * NVAR) {

    assert(nPhysical > 0 && "Physical grid cell count must be atleast 1");
}

std::size_t tcaf::GodunovFirstOrder::getRequiredGhosts() const {
    return reconstructionScheme_.getRequiredGhosts();
}

void tcaf::GodunovFirstOrder::computeFaceFluxes(std::span<const double> W, const MeshSpec& mesh,
                                                [[maybe_unused]] double dt, std::span<double> F) {

    assert(mesh.nphysical == nPhysical_ &&
           "Grid cell count for the axis sweep does not match with mesh spec");
    assert(F.size() == ((nPhysical_ + 1) * NVAR) && "Face Flux array size is out of bounds");

    /*======================================================================================================*
     *                     -- Godunov 1st Order Flux Computation Logic --                                   *
     *                                                                                                      *
     *         - Using the base class reference, call computeFaceStates method which using W computes       *
     *           vectors WL_ and WR_ (member variables of the class intialised using the constructor).      *
     *                                                                                                      *
     *         - Create read-only views of WL_ and WR_ (reference window created using span) and point      *
     *           the views towards the values of WK_ (K = L or R).                                          *
     *                                                                                                      *
     *         - In the loop, for each j-th face, we call computeFlux method using reference of base        *
     *           class RiemannSolver.                                                                       *
     *======================================================================================================*/

    reconstructionScheme_.computeFaceStates(W, mesh, WL_, WR_);

    std::span<const double> viewWL(WL_), viewWR(WR_);
    for (std::size_t j = 0; j <= nPhysical_; ++j) {
        riemannSolver_.computeFlux(viewWL.subspan(j * NVAR, NVAR), viewWR.subspan(j * NVAR, NVAR),
                                   F.subspan(j * NVAR, NVAR));
    }
}