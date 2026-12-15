#pragma once
#include <span>

namespace tcaf {

    class RiemannSolver {
    public:
        virtual ~RiemannSolver() = default;

        /*==================================================================================================*
         *   -  the inputs are primitive states in Primitive order, and each span has size NVAR;            *
         *                                                                                                  *
         *   -  the AX0_VEL slot holds the normal velocity and AX1_VEL the transverse one, and making that  *
         *      true is the sweep's job, not the solver's;                                                  *
         *                                                                                                  *
         *   -  the output F is in Conserved order: mass flux, normal-momentum flux, transverse-momentum    *
         *      flux, energy flux.                                                                          *
         *==================================================================================================*/

        virtual void computeFlux(std::span<const double> WL, std::span<const double> WR,
                                 std::span<double> F) const = 0;
    };

}
