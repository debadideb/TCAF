#pragma once

#include <span>

#include "tcaf/core/IdealGasEOS.hpp"
#include "tcaf/core/RiemannSolver.hpp"

namespace tcaf {
    class ExactRiemannSolver : public RiemannSolver {
    private:
        const IdealGasEOS& eos_;

    public:
        struct StarRegionState {
            double p;
            double u;
        };

        explicit ExactRiemannSolver(const IdealGasEOS&);
        ExactRiemannSolver(const IdealGasEOS&&) = delete;

        StarRegionState solveStarRegion(std::span<const double> WL, std::span<const double> WR) const;

        void riemannSolutionAtS(std::span<const double> WL, std::span<const double> WR,
                                StarRegionState starState, double S, std::span<double> W) const;
        void computeFlux(std::span<const double> WL, std::span<const double> WR,
                         std::span<double> F) const override;
    };
}
