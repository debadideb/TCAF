#include "problems/BondiFlow.hpp"
#include "problems/BondiFlowArcLength.hpp"
#include "ODESolver.hpp"
#include "RK4Method.hpp"
#include "CSVWriter.hpp"

#include <vector>
#include <string>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>

/* -------------------------------------------------------------------------------------------
 * Two integration methods live in this one binary, selected by --method:

 * rparam (default) : radius-parametrized. Singular du/dr = N/D, state {u, a}, indep r.
 *                    CSV columns: t, u, a  (the "t" column actually holds r).
  
 * arclength        : desingularized dr/ds = D, du/ds = N, state {r, u}, indep s (dummy).
 *                    a is closed algebraically from Bernoulli. CSV columns: s, r, u, a.
 
 ! arclength's first CSV column is s (the flow parameter), NOT radius r -- r is column 2.
-----------------------------------------------------------------------------------------------*/

/* ---------------------------------------------------------------------------------------------
 ? rparam = "radius-parametrized": the ODE's independent variable is r (du/dr = N/D).

 ! EXACTLY the original behavior -- flags, defaults, and output format must stay unchanged.
------------------------------------------------------------------------------------------------*/

static int runRparam(int argc, char* argv[]) {
    double gamma  = 4.0/3.0;
    double E_inf  = 0.01;
    double r_init = 600.0;
    double r_end  = 1.0;
    double U_init = 1e-6;
    double h      = -0.05;
    std::string output = "../output/Bondi_Radial_Integration/Bondi_solution.csv";

    for (int i = 1; i + 1 < argc; ++i) {
        if      (std::strcmp(argv[i], "--gamma")  == 0) gamma  = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--E_inf")  == 0) E_inf  = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--r_init") == 0) r_init = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--r_end")  == 0) r_end  = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--U_init") == 0) U_init = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--h")      == 0) h      = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--output") == 0) output = argv[++i];
    }

    BondiFlow problem(gamma);
    RK4Method rk4;

    double Init_Cs = std::sqrt((gamma - 1.0) * (E_inf - 0.5*U_init*U_init + 1.0/r_init));
    std::vector<double> y0 = {U_init, Init_Cs};

    ODESolver solver(problem, rk4, y0, r_init, h);
    auto trajectory = solver.solve(r_end);

    CSVWriter writer(output);
    writer.write(problem.variableNames(), trajectory);

    return 0;
}

/* --------------------------------------------------------------------------------------------------------
 * arclength: desingularized integration, dr/ds = D, du/ds = N, state {r, u}, indep s.
 * a (Sound Speed) is closed algebraically from Bernoulli, so energy is exact and M = 1 is not singular.
 * Output CSV columns s, r, u, a are written at 17 sig figs (full double round-trip, so
 * energy recomputed from the file is exact).
 
 ? Shares --gamma/--E_inf/--U_init/--h with rparam (E_inf and U_init are the same physical
 ? quantities); adds --r_min/--r_max/--max_steps. h sign sets direction (h < 0 = inward).
 ? max_steps is a safety cap (s-span unknown a priori); integration starts at s = 0 (dummy).
 ? Stop condition: terminate when r leaves [r_min, r_max]; state y = {r, u}, so r is y[0].

 ! CSV column 1 is s (the flow parameter), NOT radius r -- r is column 2.
-------------------------------------------------------------------------------------------------------------*/

static int runArcLength(int argc, char* argv[]) {
    double gamma  = 4.0/3.0;
    double E_inf  = 0.01;
    double r_init = 600.0;
    double U_init = 1e-6;
    double h      = -0.05;
    double r_min  = 1.5;
    double r_max  = 1e9;
    std::size_t max_steps = 2000000;
    std::string output = "../output/Bondi_Arclength_Integration/Bondi_arclength.csv";

    for (int i = 1; i + 1 < argc; ++i) {
        if      (std::strcmp(argv[i], "--gamma")     == 0) gamma     = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--E_inf")     == 0) E_inf     = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--r_init")    == 0) r_init    = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--U_init")    == 0) U_init    = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--h")         == 0) h         = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--r_min")     == 0) r_min     = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--r_max")     == 0) r_max     = std::strtod(argv[++i], nullptr);
        else if (std::strcmp(argv[i], "--max_steps") == 0) max_steps = static_cast<std::size_t>(std::strtoull(argv[++i], nullptr, 10));
        else if (std::strcmp(argv[i], "--output")    == 0) output    = argv[++i];
    }

    ODESolver::StopCondition stop = [&](double s, const std::vector<double>& y){
        return y[0] > r_max || y[0] < r_min;
    };

    BondiFlowArcLength problem(gamma, E_inf);
    RK4Method rk4;
    std::vector<double> y0 = {r_init, U_init};

    ODESolver solver(problem, rk4, y0, 0.0, h);
    auto trajectory = solver.solveUntil(stop, max_steps);

    std::vector<std::pair<double, std::vector<double>>> augmented;
    augmented.reserve(trajectory.size());
    for (const auto& [s, y] : trajectory) {
        double a = std::sqrt(problem.soundSpeedSq(y[0], y[1]));
        augmented.push_back({s, {y[0], y[1], a}});
    }

    CSVWriter writer(output);
    writer.write({"r", "u", "a"}, augmented, "s", 17);

    return 0;
}

/* -------------------------------------------------------------------------------------------
 ? main: select the integration method (default rparam = the original behavior).
---------------------------------------------------------------------------------------------- */

int main(int argc, char* argv[]) {
    std::string method = "rparam";
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::strcmp(argv[i], "--method") == 0) method = argv[i + 1];
    }

    if (method == "rparam")    return runRparam(argc, argv);
    if (method == "arclength") return runArcLength(argc, argv);

    std::fprintf(stderr, "Unknown --method '%s' (expected 'rparam' or 'arclength')\n", method.c_str());
    return 1;
}
