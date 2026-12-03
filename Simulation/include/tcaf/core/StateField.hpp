#pragma once

#include <cassert>
#include <cstddef>
#include <span>
#include <vector>

namespace tcaf {
    class StateField {
    private:
        std::size_t nentries_;
        std::size_t nvar_;
        std::vector<double> data_;

    public:
        StateField(std::size_t nentries, std::size_t nvar)
            : nentries_(nentries), nvar_(nvar), data_(nentries * nvar) {
            assert(nvar_ > 0);
        }

        std::span<double> operator[](std::size_t index) {
            assert(index < nentries_);
            double* starting_pointer = data_.data() + index * nvar_;
            return {starting_pointer, nvar_};
        }

        std::span<const double> operator[](std::size_t index) const {
            assert(index < nentries_);
            const double* starting_pointer = data_.data() + index * nvar_;
            return {starting_pointer, nvar_};
        }

        std::size_t getEntries() const { return nentries_; }
        std::size_t getVars() const { return nvar_; }
    };

} // namespace tcaf
