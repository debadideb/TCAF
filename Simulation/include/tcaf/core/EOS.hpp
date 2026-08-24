#pragma once

namespace tcaf {
    class EOS {
    public:
        virtual ~EOS() = default;
        virtual double pressure(double rho, double e) const = 0;
        virtual double internalEnergy(double rho, double p) const = 0;
        virtual double soundSpeed(double rho, double p) const = 0;
    };
}
