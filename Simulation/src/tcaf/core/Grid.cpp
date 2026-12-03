#include "tcaf/core/Grid.hpp"

#include <cassert>
#include <cstddef>
#include <numbers>
#include <span>
#include <vector>

namespace {

    void setUniformFaces(tcaf::AxisSpec spec, std::size_t nghost, std::span<double> faces) {

        assert(faces.size() == (spec.nphysical + 2 * nghost + 1) && "1-D array named 'faces' has wrong size");

        double delta = (spec.max - spec.min) / static_cast<double>(spec.nphysical);

        for (std::size_t k = 0; k < faces.size(); ++k) {
            double s = static_cast<double>(k) - static_cast<double>(nghost);
            faces[k] = spec.min + s * delta;
        }
        faces[nghost] = spec.min;
        faces[nghost + spec.nphysical] = spec.max;
    }

    void computeCentresAndWidths(std::span<const double> faces, std::span<double> centres,
                                 std::span<double> widths) {

        assert(centres.size() == widths.size() && "1-D arrays 'centres' & 'widths' are not equal in size");
        assert(faces.size() == centres.size() + 1 && "1-D arrays read past the end of the array");

        for (std::size_t k = 0; k < centres.size(); ++k) {
            centres[k] = (faces[k] + faces[k + 1]) / 2;
            widths[k] = (faces[k + 1] - faces[k]);
        }
    }

    void computeAreaFactors(tcaf::Geometry geometry, std::span<const double> faces,
                            std::span<const double> centres, std::span<const double> widths,
                            std::span<double> faceFactor, std::span<double> cellFactor) {

        assert(faceFactor.size() == widths.size() + 1 && "1-D array 'faceFactor' has wrong dimension");
        assert(cellFactor.size() == widths.size() && "1-D array 'cellFactor' has wrong dimension");

        for (std::size_t i = 0; i < faceFactor.size(); ++i) {
            switch (geometry) {
            case tcaf::Geometry::Cartesian:
                faceFactor[i] = 1;
                break;
            case tcaf::Geometry::Cylindrical:
                faceFactor[i] = 2 * std::numbers::pi * faces[i];
                break;
            }
        }
        for (std::size_t i = 0; i < cellFactor.size(); ++i) {
            switch (geometry) {
            case tcaf::Geometry::Cartesian:
                cellFactor[i] = widths[i];
                break;
            case tcaf::Geometry::Cylindrical:
                cellFactor[i] = 2 * std::numbers::pi * centres[i] * widths[i];
                break;
            }
        }
    }

}

tcaf::Grid::Grid(Geometry geometry, AxisSpec axis_0, AxisSpec axis_1, std::size_t nghost)
    : geometry_(geometry),
      nghost_(nghost),
      ax0NPhysical_(axis_0.nphysical),
      ax1NPhysical_(axis_1.nphysical),
      ax0NTotal_(axis_0.nphysical + 2 * nghost),
      ax1NTotal_(axis_1.nphysical + 2 * nghost),
      ax0Face_(ax0NTotal_ + 1),
      ax1Face_(ax1NTotal_ + 1),
      ax0Centre_(ax0NTotal_),
      ax1Centre_(ax1NTotal_),
      ax0Width_(ax0NTotal_),
      ax1Width_(ax1NTotal_),
      ax0AreaFactor_(ax0NTotal_ + 1),
      ax1AreaFactor_(ax0NTotal_) {

    assert(axis_0.nphysical > 0 &&
           "Axis-0 (Cartesian: x-Axis, Cylindrical: r-Axis) must have at least one physical cell");

    assert(axis_1.nphysical > 0 &&
           "Axis-1 (Cartesian: y-Axis, Cylindrical: z-Axis) must have at least one physical cell");

    assert(
        axis_0.max > axis_0.min &&
        "Max position on Axis-0 (Cartesian: x-Axis, Cylindrical: r-Axis) must be greater than min position");

    assert(
        axis_1.max > axis_1.min &&
        "Max position on Axis-1 (Cartesian: y-Axis, Cylindrical: z-Axis) must be greater than min position");

    if (geometry_ == Geometry::Cylindrical)
        assert(axis_0.min >= 0.0 &&
               "For cylindrical co-ordinate system minimum radial distance must be zero or positive");

    setUniformFaces(axis_0, nghost_, ax0Face_);
    setUniformFaces(axis_1, nghost_, ax1Face_);

    computeCentresAndWidths(ax0Face_, ax0Centre_, ax0Width_);
    computeCentresAndWidths(ax1Face_, ax1Centre_, ax1Width_);

    computeAreaFactors(geometry_, ax0Face_, ax0Centre_, ax0Width_, ax0AreaFactor_, ax1AreaFactor_);
}
