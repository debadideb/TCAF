#pragma once

#include <cstddef>
#include <span>

#include "tcaf/core/EOS.hpp"

namespace tcaf {

    void toPrimitive(std::span<const double> U, const EOS& eos, std::span<double> W);

    void toConserved(std::span<const double> W, const EOS& eos, std::span<double> U);

}