#pragma once

#include <cstddef>
#include <span>
#include <vector>

#include "tcaf/core/FluxScheme.hpp"
#include "tcaf/core/ReconstructionScheme.hpp"
#include "tcaf/core/RiemannSolver.hpp"

namespace tcaf {
    class GodunovFirstOrder final : public FluxScheme {
    private:
        const ReconstructionScheme& reconstructionScheme_;
        const RiemannSolver& riemannSolver_;
        std::size_t nPhysical_;
        std::vector<double> WL_;
        std::vector<double> WR_;

    public:
        GodunovFirstOrder(const ReconstructionScheme&, const RiemannSolver&, std::size_t nPhysical);
        GodunovFirstOrder(const ReconstructionScheme&&, const RiemannSolver&, std::size_t nPhysical) = delete;
        GodunovFirstOrder(const ReconstructionScheme&, const RiemannSolver&&, std::size_t nPhysical) = delete;

        void computeFaceFluxes(std::span<const double> W, const MeshSpec& mesh, double dt,
                               std::span<double> F) override;
        std::size_t getRequiredGhosts() const override;
    };
}