// Grid: standalone numerical test (Subphase 0.1, item 4).
//
// Every expected number below was predicted BEFORE the code existed (STATE.md, 2026-11-27,
// Python), then confirmed by scratchpad probes. This file freezes them so a later change to
// Grid cannot silently move a face, swap an axis, or break a geometry factor.
//
// Two grid shapes are used throughout:
//   * the PREDICTION grid: axis 0 in [0,1] with 100 cells, axis 1 in [0,2] with 40, nghost = 2
//   * LOPSIDED grids: 5 x 2 cells, nghost = 1, so M0 = 7, M1 = 4, M0+1 = 8, M1+1 = 5 all
//     differ. A square or near-square grid hid two axis bugs in this class; this one can't.
//
// Rejected inputs (constructor asserts, out-of-range indices) live in test_grid_death.cpp.

#include "tcaf/core/FloatingPointTraps.hpp"
#include "tcaf/core/Grid.hpp"

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numbers>
#include <vector>

namespace {

    using tcaf::Geometry;
    using tcaf::Grid;
    constexpr double pi = std::numbers::pi;

    int failures = 0;

    void check(bool ok, const char* what) {
        std::printf("  %s  %s\n", ok ? "pass" : "FAIL", what);
        if (!ok)
            ++failures;
    }

    // Relative closeness. Never compare computed doubles with == unless exactness is the point
    // (pinned faces, the axis face area) -- and then say so in the check's text.
    bool near(double a, double b, double relTol) {
        return std::fabs(a - b) <= relTol * std::fmax(std::fabs(b), 1e-300);
    }

    // The prediction grid, in either geometry.
    Grid predictionGrid(Geometry g) {
        return Grid(g, {0.0, 1.0, 100}, {0.0, 2.0, 40}, 2);
    }

    // ------------------------------------------------------------------------------------
    // 1. Counts and index maps
    // ------------------------------------------------------------------------------------

    // One index map, checked two ways. A bijection test alone cannot see layout (a j-fast map
    // passes it), so strides are checked too: stepping i moves +1, stepping j moves +rowLength.
    template <class Map>
    void checkIndexMap(const char* name, Map map, std::size_t nI, std::size_t nJ, std::size_t count,
                       std::size_t rowLength) {
        std::printf(" %s (%zu x %zu, row length %zu)\n", name, nI, nJ, rowLength);
        std::vector<int> hits(count, 0);
        bool inRange = true;
        for (std::size_t j = 0; j < nJ; ++j) {
            for (std::size_t i = 0; i < nI; ++i) {
                const std::size_t k = map(i, j);
                if (k < count)
                    ++hits[k];
                else
                    inRange = false;
            }
        }
        bool onceEach = true;
        for (int h : hits)
            onceEach = onceEach && (h == 1);
        check(inRange, "every index < count");
        check(onceEach, "every slot used exactly once");
        check(map(nI - 1, nJ - 1) == count - 1, "last legal (i, j) -> count - 1");
        check(map(1, 0) - map(0, 0) == 1 && map(nI - 1, 1) - map(nI - 2, 1) == 1, "stride along i is 1");
        check(map(0, 1) - map(0, 0) == rowLength && map(2, nJ - 1) - map(2, nJ - 2) == rowLength,
              "stride along j is the row length");
    }

    void testCountsAndIndexMaps() {
        std::printf("[1] counts and index maps\n");
        const Grid p = predictionGrid(Geometry::Cartesian);
        check(p.getAx0NTotal() == 104 && p.getAx1NTotal() == 44, "prediction grid: M0 = 104, M1 = 44");
        check(p.getNCells() == 4576, "prediction grid: 4576 cells");
        check(p.getNAx0Faces() == 4620, "prediction grid: 4620 axis-0 faces");
        check(p.getNAx1Faces() == 4680, "prediction grid: 4680 axis-1 faces");
        check(p.getAx0PhysicalBegin() == 2 && p.getAx0PhysicalEnd() == 102, "physical i range [2, 102)");
        check(p.getAx1PhysicalBegin() == 2 && p.getAx1PhysicalEnd() == 42, "physical j range [2, 42)");

        const Grid g(Geometry::Cartesian, {0.0, 1.0, 5}, {0.0, 1.0, 2}, 1);
        check(g.getAx0NTotal() == 7 && g.getAx1NTotal() == 4, "lopsided: M0 = 7, M1 = 4");
        check(g.getNCells() == 28 && g.getNAx0Faces() == 32 && g.getNAx1Faces() == 35,
              "lopsided: 28 cells, 32 axis-0 faces, 35 axis-1 faces");
        checkIndexMap(
            "cellIndex", [&](std::size_t i, std::size_t j) { return g.cellIndex(i, j); }, 7, 4, 28, 7);
        checkIndexMap(
            "ax0FaceIndex", [&](std::size_t i, std::size_t j) { return g.ax0FaceIndex(i, j); }, 8, 4, 32, 8);
        checkIndexMap(
            "ax1FaceIndex", [&](std::size_t i, std::size_t j) { return g.ax1FaceIndex(i, j); }, 7, 5, 35, 7);
    }

    // ------------------------------------------------------------------------------------
    // 2. Faces, centres, widths (geometry-free)
    // ------------------------------------------------------------------------------------

    // Checks one axis against the uniform rule  face[k] = min + (k - nghost) * delta.
    void checkAxis(const char* name, const Grid& g, int axis, double min, double max, std::size_t n,
                   double firstCentre) {
        std::printf(" %s\n", name);
        const std::size_t ng = g.getNGhost();
        const std::size_t m = axis == 0 ? g.getAx0NTotal() : g.getAx1NTotal();
        auto face = [&](std::size_t k) { return axis == 0 ? g.getAx0Face(k) : g.getAx1Face(k); };
        auto centre = [&](std::size_t k) { return axis == 0 ? g.getAx0Centre(k) : g.getAx1Centre(k); };
        auto width = [&](std::size_t k) { return axis == 0 ? g.getAx0Width(k) : g.getAx1Width(k); };
        const double delta = (max - min) / static_cast<double>(n);

        check(face(ng) == min, "first physical face EXACTLY min (pinned)");
        check(face(ng + n) == max, "last physical face EXACTLY max (pinned)");

        bool onFormula = true, increasing = true, midpoints = true, widthsOk = true;
        for (std::size_t k = 0; k <= m; ++k) {
            const double want = min + (static_cast<double>(k) - static_cast<double>(ng)) * delta;
            onFormula = onFormula && (near(face(k), want, 1e-14) || std::fabs(face(k) - want) < 1e-15);
        }
        double physicalWidthSum = 0.0;
        for (std::size_t k = 0; k < m; ++k) {
            increasing = increasing && face(k + 1) > face(k);
            midpoints = midpoints && centre(k) == (face(k) + face(k + 1)) / 2;
            widthsOk = widthsOk && width(k) > 0.0 && near(width(k), delta, 1e-13);
            if (k >= ng && k < ng + n)
                physicalWidthSum += width(k);
        }
        check(onFormula, "every face (ghosts included) = min + (k - nghost) * delta");
        check(increasing, "faces strictly increasing");
        check(midpoints, "every centre = midpoint of its two faces (bit-exact)");
        check(widthsOk, "every width > 0 and = delta to 1e-13");
        check(near(centre(ng), firstCentre, 1e-14), "first physical centre as predicted");
        check(near(physicalWidthSum, max - min, 1e-13), "physical widths sum to max - min");
    }

    void testFacesCentresWidths() {
        std::printf("[2] faces, centres, widths\n");
        const Grid p = predictionGrid(Geometry::Cartesian);
        checkAxis("prediction grid, axis 0: [0,1], 100 cells", p, 0, 0.0, 1.0, 100, 0.005);
        checkAxis("prediction grid, axis 1: [0,2], 40 cells", p, 1, 0.0, 2.0, 40, 0.025);
        check(near(p.getAx0Face(0), -0.02, 1e-14) && near(p.getAx0Face(104), 1.02, 1e-14),
              "axis-0 ghost faces span [-0.02, 1.02]");
        check(near(p.getAx1Face(0), -0.1, 1e-14) && near(p.getAx1Face(44), 2.1, 1e-14),
              "axis-1 ghost faces span [-0.1, 2.1]");

        // Distinct ranges per axis: an axis swap anywhere in Grid shows up as wrong numbers.
        // Widths 0.5 and 0.25, never 1: multiplying by 1 hides a dropped factor.
        const Grid l(Geometry::Cartesian, {-1.0, 1.5, 5}, {10.0, 10.5, 2}, 1);
        checkAxis("lopsided, axis 0: [-1,1.5], 5 cells (negative min)", l, 0, -1.0, 1.5, 5, -0.75);
        checkAxis("lopsided, axis 1: [10,10.5], 2 cells", l, 1, 10.0, 10.5, 2, 10.125);

        // 49 * (1/49) = 0.99999999999999989 in floating point; the pin must still give 1.0.
        const Grid pin(Geometry::Cartesian, {0.0, 1.0, 49}, {0.0, 1.0, 3}, 2);
        check(pin.getAx0Face(51) == 1.0, "pin case [0,1] with 49 cells: last physical face EXACTLY 1.0");
    }

    // ------------------------------------------------------------------------------------
    // 3. Geometry independence: faces, centres and widths must not depend on the geometry
    // ------------------------------------------------------------------------------------

    void testGeometryIndependence() {
        std::printf("[3] geometry independence\n");
        const Grid c = predictionGrid(Geometry::Cartesian);
        const Grid y = predictionGrid(Geometry::Cylindrical);
        bool same = true;
        for (std::size_t k = 0; k <= c.getAx0NTotal(); ++k)
            same = same && y.getAx0Face(k) == c.getAx0Face(k);
        for (std::size_t k = 0; k <= c.getAx1NTotal(); ++k)
            same = same && y.getAx1Face(k) == c.getAx1Face(k);
        for (std::size_t k = 0; k < c.getAx0NTotal(); ++k)
            same = same && y.getAx0Centre(k) == c.getAx0Centre(k) && y.getAx0Width(k) == c.getAx0Width(k);
        for (std::size_t k = 0; k < c.getAx1NTotal(); ++k)
            same = same && y.getAx1Centre(k) == c.getAx1Centre(k) && y.getAx1Width(k) == c.getAx1Width(k);
        check(same, "Cartesian and cylindrical faces/centres/widths bit-identical");
    }

    // ------------------------------------------------------------------------------------
    // 4. Areas and volumes
    // ------------------------------------------------------------------------------------

    void testCartesianAreasVolumes() {
        std::printf("[4] Cartesian areas and volumes (prediction grid)\n");
        const Grid g = predictionGrid(Geometry::Cartesian);
        check(near(g.getAx0FaceArea(50, 20), 0.05, 1e-13), "x-face area = 1 * dy = 0.05");
        check(near(g.getAx1FaceArea(50, 20), 0.01, 1e-13), "y-face area = dx = 0.01");
        check(near(g.getVolume(50, 20), 5e-4, 1e-13), "volume = dx * dy = 5e-4");
        double sumV = 0.0;
        for (std::size_t j = 2; j < 42; ++j)
            for (std::size_t i = 2; i < 102; ++i)
                sumV += g.getVolume(i, j);
        // Summing 4000 terms rounds at every step: expect ~1e-13 relative, not 1e-16.
        check(near(sumV, 2.0, 1e-12), "sum of physical volumes = 1 * 2 = 2.0");
    }

    void testCylindricalAreasVolumes() {
        std::printf("[5] cylindrical areas and volumes (prediction grid)\n");
        const Grid g = predictionGrid(Geometry::Cylindrical);
        const std::size_t iAxis = g.getAx0PhysicalBegin();   // 2: first physical cell; its LEFT face is R = 0
        const std::size_t iLast = g.getAx0PhysicalEnd() - 1; // 101: last physical cell
        const std::size_t iOuterFace = g.getAx0PhysicalEnd();          // 102: R-face at R = 1
        const std::size_t j = 20;                                      // any row; dz = 0.05 everywhere
        const std::size_t nR = g.getAx0NPhysical();                    // 100
        (void)iAxis, (void)iLast, (void)iOuterFace, (void)j, (void)nR; // delete once you use them

        // Predictions (STATE.md):
        //   R-face area at the axis      exactly 0.0               (== on purpose: exactness IS the property)
        //   R-face area at R = 1         2*pi*1*0.05 = 0.1*pi
        //   axis-cell volume             1.5707963267948967e-05    (= pi * 0.01^2 * 0.05)
        //   last / axis-cell volume      2*nR - 1                  (V grows like 2k+1, k = 0 at the axis)
        //   sum of physical volumes      2*pi                      (cylinder: pi * 1^2 * 2)
        //   sum of z-face areas, one row pi                        (disc of radius 1)
        //   ghost volumes at i = 0, 1    -3 and -1 times the axis-cell volume (k = -2, -1)

        // TODO(human): one check(...) per prediction above, using near(a, b, tol) or ==.
    }

    void testLopsidedAreasVolumes() {
        std::printf("[6] lopsided areas and volumes, both geometries\n");
        // R in [0,2.5], 5 cells (dR = 0.5); z in [10,10.5], 2 cells (dz = 0.25); nghost = 1.
        // Widths never 1: multiplying by 1 hides a dropped factor (a planted bug proved it).
        const Grid y(Geometry::Cylindrical, {0.0, 2.5, 5}, {10.0, 10.5, 2}, 1);
        check(y.getAx0FaceArea(1, 1) == 0.0, "cyl: axis R-face (i = 1) area EXACTLY 0");
        check(near(y.getAx0FaceArea(6, 1), 1.25 * pi, 1e-14), "cyl: outer R-face = 2*pi*2.5*0.25 = 1.25*pi");
        check(near(y.getAx0FaceArea(7, 1), 1.5 * pi, 1e-14), "cyl: outer GHOST R-face (entry M0) = 1.5*pi");
        check(near(y.getVolume(1, 1), 0.0625 * pi, 1e-14) && near(y.getVolume(5, 1), 0.5625 * pi, 1e-14),
              "cyl: volumes 0.0625*pi (axis cell), 9x that (last physical)");
        check(near(y.getVolume(0, 1), -0.0625 * pi, 1e-14) && near(y.getVolume(6, 1), 0.6875 * pi, 1e-14),
              "cyl: ghost volumes -1x (across the axis), 11x (outer) the axis-cell volume");
        bool zAreaFlat = true;
        for (std::size_t i = 0; i < y.getAx0NTotal(); ++i)
            zAreaFlat = zAreaFlat && y.getAx1FaceArea(i, 0) == y.getAx1FaceArea(i, 4);
        check(zAreaFlat, "cyl: z-face area independent of j");

        // x in [-1,1.5], 5 cells (dx = 0.5); y in [10,10.5], 2 cells (dy = 0.25); nghost = 1.
        const Grid c(Geometry::Cartesian, {-1.0, 1.5, 5}, {10.0, 10.5, 2}, 1);
        check(near(c.getAx0FaceArea(0, 0), 0.25, 1e-14) && near(c.getAx0FaceArea(7, 3), 0.25, 1e-14),
              "cart: x-face area = dy = 0.25, both ghost ends");
        check(near(c.getAx1FaceArea(0, 0), 0.5, 1e-14) && near(c.getVolume(6, 3), 0.125, 1e-14),
              "cart: y-face area = dx = 0.5, volume 0.125, ghosts included");
    }

} // namespace

int main() {
    tcaf::enableFloatingPointTraps(); // Debug: the first NaN/inf stops the run at the line that made it
    testCountsAndIndexMaps();
    testFacesCentresWidths();
    testGeometryIndependence();
    testCartesianAreasVolumes();
    testCylindricalAreasVolumes();
    testLopsidedAreasVolumes();
    std::printf("\n%s: %d failure(s)\n", failures == 0 ? "GRID TEST PASSED" : "GRID TEST FAILED", failures);
    return failures == 0 ? 0 : 1;
}
