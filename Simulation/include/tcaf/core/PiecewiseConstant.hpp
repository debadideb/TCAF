#pragma once

#include <cstddef>
#include <span>

#include "tcaf/core/ReconstructionScheme.hpp"

namespace tcaf {

    class PiecewiseConstant final : public ReconstructionScheme {
    private:
        static constexpr std::size_t requiredGhosts_ = 1;

        /*============================================================================================*
         *            -- Face States calculation follows below formula:                               *
         *                                                                                            *
         *               - WL[j] = State Left of Face j  = W[j-th cell + nghost - 1]                  *
         *               - WR[j] = State Right of Face j = W[j-th cell + nghost]                      *
         *============================================================================================*/

    public:
        void computeFaceStates(std::span<const double> W, const MeshSpec& mesh, std::span<double> WL,
                               std::span<double> WR) const override;

        std::size_t getRequiredGhosts() const override;
    };
}