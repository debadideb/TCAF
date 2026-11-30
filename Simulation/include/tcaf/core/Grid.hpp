#pragma once

#include <cassert>
#include <cstddef>
#include <vector>

namespace tcaf {

    enum class Geometry { Cartesian, Cylindrical };
    struct AxisSpec {
        double min, max;
        std::size_t nreal;
    };

    class Grid {
    private:
        Geometry geometry_;
        std::size_t nghost_;    /* Number of the ghost cells needed to implement boundary conditions */
        std::size_t ax0NReal_;  /* Number of the compute/real grid cells in axis-0 direction */
        std::size_t ax1NReal_;  /* Number of the compute/real grid cells in axis-1 direction */
        std::size_t ax0NTotal_; /* Compute/Real + ghost cells in axis-0 direction */
        std::size_t ax1NTotal_; /* Compute/Real + ghost cells in axis-1 direction */

        std::vector<double> ax0Face_;
        std::vector<double> ax1Face_;
        std::vector<double> ax0Centre_;
        std::vector<double> ax1Centre_;
        std::vector<double> ax0Width_;
        std::vector<double> ax1Width_;
        std::vector<double> ax0AreaFactor_;
        std::vector<double> ax1AreaFactor_;

    public:
        Grid(Geometry geometry, AxisSpec axis_0, AxisSpec axis_1, std::size_t nghost)
            : geometry_(geometry),
              nghost_(nghost),
              ax0NReal_(axis_0.nreal),
              ax1NReal_(axis_1.nreal),
              ax0NTotal_(axis_0.nreal + 2 * nghost),
              ax1NTotal_(axis_1.nreal + 2 * nghost),
              ax0Face_(ax0NTotal_ + 1),
              ax1Face_(ax1NTotal_ + 1),
              ax0Centre_(ax0NTotal_),
              ax1Centre_(ax1NTotal_),
              ax0Width_(ax0NTotal_),
              ax1Width_(ax1NTotal_),
              ax0AreaFactor_(ax0NTotal_ + 1),
              ax1AreaFactor_(ax0NTotal_) {

            assert(
                axis_0.nreal > 0 &&
                "Axis-0 (Cartesian: x-Axis, Cylindrical: r-Axis) must have at least one real/compute cell");
            assert(
                axis_1.nreal > 0 &&
                "Axis-1 (Cartesian: y-Axis, Cylindrical: z-Axis) must have at least one real/compute cell");
            assert(axis_0.max > axis_0.min && "Max position on Axis-0 (Cartesian: x-Axis, Cylindrical: "
                                              "r-Axis) must be greater than min position");
            assert(axis_1.max > axis_1.min && "Max position on Axis-1 (Cartesian: y-Axis, Cylindrical: "
                                              "z-Axis) must be greater than min position");
            if (geometry_ == Geometry::Cylindrical)
                assert(axis_0.min >= 0.0 &&
                       "For cylindrical co-ordinate system minimum radial distance must be zzero or positve");
        }

        Geometry getGeometry() const { return geometry_; }

        std::size_t getNGhost() const { return nghost_; }
        std::size_t getAx0NReal() const { return ax0NReal_; }
        std::size_t getAx1NReal() const { return ax1NReal_; }
        std::size_t getAx0NTotal() const { return ax0NTotal_; }
        std::size_t getAx1NTotal() const { return ax1NTotal_; }

        std::size_t getAx0RealBegin() const { return nghost_; }
        std::size_t getAx0RealEnd() const { return nghost_ + ax0NReal_; }
        std::size_t getAx1RealBegin() const { return nghost_; }
        std::size_t getAx1RealEnd() const { return nghost_ + ax1NReal_; }

        double getAx0Width(std::size_t i) const {
            assert(i < ax0Width_.size() && "axis-0 cell index is out of range");
            return ax0Width_[i];
        }
        double getAx1Width(std::size_t j) const {
            assert(j < ax1Width_.size() && "axis-1 cell index is out of range");
            return ax1Width_[j];
        }
        double getAx0Centre(std::size_t i) const {
            assert(i < ax0Centre_.size() && "axis-0 cell centre index is out of bounds");
            return ax0Centre_[i];
        }
        double getAx1Centre(std::size_t j) const {
            assert(j < ax1Centre_.size() && "axis-1 cell centre index is out of bounds");
            return ax1Centre_[j];
        }
        double getAx0Face(std::size_t i) const {
            assert(i < ax0Face_.size() && "axis-0 cell face index is out of bounds");
            return ax0Face_[i];
        }
        double getAx1Face(std::size_t j) const {
            assert(j < ax1Face_.size() && "axis-1 cell face index is out of bounds");
            return ax1Face_[j];
        }

        double getAx0FaceArea(std::size_t i, std::size_t j) const {
            assert(i < ax0AreaFactor_.size() && "axis-0 index of face area is out of bounds");
            assert(j < ax1Width_.size() && "axis-1 index of face area is out of bounds");

            return ax0AreaFactor_[i] * ax1Width_[j];
        }
        double getAx1FaceArea(std::size_t i, [[maybe_unused]] std::size_t j) const {
            assert(i < ax1AreaFactor_.size() && "axis-0 face area index is out of bounds");
            assert(j < ax1Face_.size() && "axis-1 face area index is out of bounds");

            return ax1AreaFactor_[i] * 1.0;
        }
        double getVolume(std::size_t i, std::size_t j) const {
            assert(i < ax1AreaFactor_.size() && "axis-0 index of cell volume is out of bounds");
            assert(j < ax1Width_.size() && "axis-1 index of cell volume is out of bounds");

            return ax1AreaFactor_[i] * ax1Width_[j];
        }

        std::size_t getNCells() const { return ax0NTotal_ * ax1NTotal_; }
        std::size_t getNAx0Faces() const { return (ax0NTotal_ + 1) * ax1NTotal_; }
        std::size_t getNAx1Faces() const { return ax0NTotal_ * (ax1NTotal_ + 1); }

        std::size_t cellIndex(std::size_t i, std::size_t j) const {
            assert(i < ax0NTotal_ && "axis-0 index is out of range");
            assert(j < ax1NTotal_ && "axis-1 index is out of range");

            return i + ax0NTotal_ * j;
        }
        std::size_t ax0FaceIndex(std::size_t i, std::size_t j) const {
            assert(i < (ax0NTotal_ + 1) && "axis-0 index is out of range");
            assert(j < ax1NTotal_ && "axis-1 index is out of range");

            return i + (ax0NTotal_ + 1) * j;
        }
        std::size_t ax1FaceIndex(std::size_t i, std::size_t j) const {
            assert(i < ax0NTotal_ && "axis-0 index is out of range");
            assert(j < (ax1NTotal_ + 1) && "axis-1 index is out of range");

            return i + ax0NTotal_ * j;
        }
    };
}
