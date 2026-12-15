#pragma once

#include "tcaf/core/EOS.hpp"
#include <span>
namespace tcaf {

    void toPrimitive(std::span<const double> U, const EOS& eos, std::span<double> W);
    void toConserved(std::span<const double> W, const EOS& eos, std::span<double> U);

}