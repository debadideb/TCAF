#pragma once

#include "tcaf/core/EOS.hpp"

namespace tcaf {
    class IdealGasEOS : public EOS {

    private:
        double gamma_;

    public:
        explicit IdealGasEOS(double gamma);

        double pressure(double rho, double e) const override;
        double internalEnergy(double rho, double p) const override;
        double soundSpeed(double rho, double p) const override;

        inline double gamma() const { return gamma_; }
    };
} // namespace tcaf
