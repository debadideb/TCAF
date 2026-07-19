# Learning C++ Through the Bondi RK4 Solver

This guide teaches fundamental C++ by reading the small program in this directory. The program solves an ordinary differential equation (ODE) with the fourth-order Runge-Kutta method (RK4) and writes the result to a CSV file.

The goal is not only to explain C++ syntax, but also the design logic: why the code is split into files, why classes are used, how the objects cooperate, and what happens from compilation to program exit.

## 1. What this project does

The example problem is a simple harmonic oscillator:

\[
\frac{dx}{dt}=v, \qquad \frac{dv}{dt}=-\omega^2x
\]

Its state is stored as a vector:

```text
y[0] = x    position
y[1] = v    velocity
```

The program:

1. reads optional command-line settings;
2. constructs a harmonic-oscillator problem;
3. constructs an RK4 stepping method;
4. gives both objects to an ODE solver;
5. repeatedly advances the solution in time; and
6. writes every `(time, state)` pair to a CSV file.

The important source files are:

```text
Bondi/
├── CMakeLists.txt
├── include/
│   ├── ODEproblem.hpp     abstract description of an ODE
│   ├── StepMethod.hpp     abstract description of one numerical step
│   ├── RK4Method.hpp      declaration of the RK4 class
│   ├── ODESolver.hpp      declaration of the time-integration controller
│   └── CSVWriter.hpp      declaration of the file writer
└── src/
    ├── main.cpp           assembles and runs the program
    ├── RK4Method.cpp      implements the RK4 calculation
    ├── ODESolver.cpp      implements the integration loop
    └── CSVWriter.cpp      implements CSV output
```

## 2. Header files: what they are and why they are needed

### Declaration versus definition

A **declaration** tells the compiler that a name exists and describes its type or interface. A **definition** provides its implementation or storage.

For example, `CSVWriter.hpp` declares a method:

```cpp
void write(const std::vector<std::string>& headers,
           const std::vector<std::pair<double, std::vector<double>>>& trajectory);
```

`CSVWriter.cpp` defines that method:

```cpp
void CSVWriter::write(
    const std::vector<std::string>& headers,
    const std::vector<std::pair<double, std::vector<double>>>& trajectory) {
    // implementation
}
```

The `CSVWriter::` prefix means “the `write` method belonging to the `CSVWriter` class.”

### Why put declarations in headers?

When `main.cpp` creates a `CSVWriter`, the compiler must already know:

- that the class exists;
- which constructors and methods it offers; and
- the size and layout of its data members.

Including the header supplies that information:

```cpp
#include "CSVWriter.hpp"
```

Separating interface and implementation gives several benefits:

- **Clarity:** a reader can understand how to use a class without reading all its internal code.
- **Reuse:** several `.cpp` files can include the same interface.
- **Maintenance:** implementation details can change without changing calling code, as long as the interface stays the same.
- **Build efficiency:** build tools can recompile only affected translation units.
- **Teamwork:** one programmer can work against an agreed interface while another implements it.

Small functions are sometimes defined directly in a header. For example, the `CSVWriter` constructor is short enough to be defined inside the class:

```cpp
CSVWriter(const std::string& filename) : filename_(filename) {}
```

A function defined inside a class definition is implicitly `inline`. Here, `inline` mainly allows the same definition to appear in several translation units without violating the one-definition rule; it does not guarantee a compiler speed optimization.

### What `#include` actually does

Before compilation, the preprocessor effectively inserts the included header's contents into the `.cpp` file. After preprocessing, each `.cpp` file becomes a separate **translation unit**.

For this project, the simplified build process is:

```text
main.cpp + included headers       ──compile──> main.o
RK4Method.cpp + included headers  ──compile──> RK4Method.o
ODESolver.cpp + included headers  ──compile──> ODESolver.o
CSVWriter.cpp + included headers  ──compile──> CSVWriter.o

all object files                  ───link────> rk4_solver
```

The compiler catches errors such as incorrect types. The linker then connects calls with definitions and reports errors such as “undefined reference” if a declared function has no linked definition.

### `#pragma once`

Every project header begins with:

```cpp
#pragma once
```

It prevents the same header from being processed more than once in one translation unit. This matters because headers can include one another. Without this protection, the compiler might see the same class definition twice.

The portable traditional alternative is an include guard:

```cpp
#ifndef RK4_METHOD_HPP
#define RK4_METHOD_HPP

// declarations

#endif
```

### Angle brackets versus quotation marks

```cpp
#include <vector>          // standard-library or configured system header
#include "ODESolver.hpp"  // project header
```

Quotation marks normally make the compiler search project/local include paths first. CMake makes the `include` directory available with:

```cmake
include_directories(include)
```

## 3. How to write a class

A class combines **state** (data members) and **behavior** (methods).

`CSVWriter` is a small example:

```cpp
class CSVWriter {
public:
    CSVWriter(const std::string& filename) : filename_(filename) {}

    void write(const std::vector<std::string>& headers,
               const std::vector<std::pair<double, std::vector<double>>>& trajectory);

private:
    std::string filename_;
};
```

The general pattern is:

```cpp
class ClassName {
public:
    // Operations available to users of the class

private:
    // Internal state and implementation details
};  // A class definition ends with a semicolon.
```

### `public` and `private`

- `public` members form the interface that outside code may use.
- `private` members may be accessed only by the class itself (and its friends).
- `protected` members, not used here, are also accessible to derived classes.

This hiding of internal state is called **encapsulation**. `CSVWriter` users can ask the object to write, but they cannot directly put the object into an invalid state by modifying `filename_`.

The trailing underscore in `filename_`, `omega_`, and `t_` is a naming convention indicating a data member. It has no special meaning to the C++ compiler.

### Objects are instances of classes

A class is a type or blueprint. An object is a particular instance:

```cpp
CSVWriter writer(output);
writer.write(problemSHO.variableNames(), trajectory);
```

Here, `writer` is one object of type `CSVWriter`, and `.` selects a method on that object.

## 4. Methods

A **method**, also called a member function, is a function associated with a class.

`ODESolver.hpp` declares:

```cpp
void advanceStep();
std::vector<std::pair<double, std::vector<double>>> solve(double t_end);
const std::vector<double>& getState() const;
double getTime() const;
```

`ODESolver.cpp` defines one of them:

```cpp
double ODESolver::getTime() const {
    return t_;
}
```

### Understanding the pieces of a method declaration

Consider:

```cpp
const std::vector<double>& getState() const;
```

- The first `const` says callers receive a read-only view of the vector.
- `std::vector<double>&` is a reference, so the vector is not copied.
- `getState` is the method name.
- `()` means it takes no arguments.
- The final `const` promises the method will not change the `ODESolver` object.

Returning a reference is efficient, but the reference is valid only while its owning `ODESolver` object still exists. Callers must not store it beyond the solver's lifetime.

### Pass by value and pass by reference

This project uses both:

```cpp
double t                         // pass a small value by copying it
const std::vector<double>& y     // pass a large object by read-only reference
std::vector<double> y_           // solver owns its own state vector
```

Use a `const T&` parameter when a function should read an existing, potentially expensive object without copying it. Use a value when a copy is intended or when the type is small, such as `double`.

### Why some methods are `const`

`RK4Method::step(...) const` calculates and returns a new state but does not alter the `RK4Method` object. Marking it `const` documents and enforces that fact. It also allows the method to be called through the `const StepMethod&` stored by `ODESolver`.

## 5. Constructors

A **constructor** initializes a new object. Its name is exactly the class name, and it has no return type—not even `void`.

```cpp
CSVWriter(const std::string& filename) : filename_(filename) {}
```

When this statement runs:

```cpp
CSVWriter writer(output);
```

C++ allocates storage for `writer`, constructs its members, and invokes the constructor with `output` as the argument.

### Member initializer lists

The part after the colon is a member initializer list:

```cpp
: filename_(filename)
```

The right-hand `filename` is the constructor parameter. The left-hand `filename_` is the object's member. This directly constructs `filename_` from the parameter.

Prefer initializer lists to assignment inside the constructor body:

```cpp
// Preferred: initialize directly
CSVWriter(const std::string& filename) : filename_(filename) {}

// Less direct: default-construct, then assign
CSVWriter(const std::string& filename) {
    filename_ = filename;
}
```

Initializer lists are mandatory for reference members, `const` members, and members that have no default constructor.

That is why `ODESolver` must initialize `problem_` and `method_` in its initializer list:

```cpp
ODESolver(const ODEProblem& problem,
          const StepMethod& method,
          const std::vector<double>& y0,
          double t0,
          double h)
    : problem_(problem), method_(method), y_(y0), t_(t0), h_(h) {}
```

The design intentionally treats the members differently:

- `problem_` is a reference: the solver uses, but does not own, the problem.
- `method_` is a reference: the solver uses, but does not own, the stepping method.
- `y_` is a value: the solver owns a copy of the current state and changes it.
- `t_` and `h_` are values owned by the solver.

Consequently, the `ODEProblem` and `StepMethod` objects must outlive the `ODESolver`. `main.cpp` satisfies this rule because `problemSHO` and `rk4` are created before `solver` and are destroyed after it.

## 6. Destructors and object lifetime

A **destructor** runs automatically when an object is destroyed. Its name is the class name prefixed with `~`, and it has no parameters or return type:

```cpp
class Example {
public:
    ~Example() {
        // release resources owned by this object
    }
};
```

Typical destructor work includes releasing memory, closing a low-level resource, or unlocking an owned resource. Modern C++ usually delegates such work to standard-library objects so cleanup happens automatically. This principle is called **RAII**: Resource Acquisition Is Initialization.

For example, `CSVWriter::write` creates:

```cpp
std::ofstream file(filename_);
```

When the method ends—normally or because an exception is thrown—`file`'s destructor closes the file. `CSVWriter` therefore needs no custom destructor. Similarly, `std::string` and `std::vector` free their own memory.

### Defaulted destructors

The abstract base class declares:

```cpp
virtual ~ODEProblem() = default;
```

- `= default` asks the compiler to generate the normal destructor.
- `virtual` ensures correct destruction through a base-class pointer or reference.

For example, if a derived problem were owned like this:

```cpp
ODEProblem* problem = new SimpleHarmonicOscillator(1.0);
delete problem;
```

a virtual destructor ensures both the derived and base parts are destroyed. In production code, `std::unique_ptr` would usually be preferred to raw `new` and `delete`.

**Rule of thumb:** if a class is intended to be used polymorphically and has any virtual methods, give it a virtual destructor.

### Destruction order in `main`

Local objects are destroyed in reverse order of construction. In simplified form:

```cpp
SimpleHarmonicOscillator problemSHO(omega); // constructed first
RK4Method rk4;                              // second
ODESolver solver(...);                      // third
CSVWriter writer(output);                   // fourth
```

At the end of `main`, destruction is `writer`, `solver`, `rk4`, then `problemSHO`. This order also keeps the two objects referenced by `solver` alive for all of the solver's lifetime.

## 7. Inheritance, interfaces, and polymorphism

The project separates **what operation is required** from **how a particular class performs it**.

### Abstract base classes

`StepMethod` is an interface-like abstract class:

```cpp
class StepMethod {
public:
    virtual ~StepMethod() = default;

    virtual std::vector<double> step(
        const ODEProblem& problem,
        double t,
        const std::vector<double>& y,
        double h) const = 0;
};
```

The important syntax is:

- `virtual` enables runtime polymorphism.
- `= 0` makes `step` a **pure virtual function**.
- A class with a pure virtual function is **abstract** and cannot be instantiated directly.

`StepMethod` therefore states a contract: every concrete step method must know how to produce a new state from a problem, current time, current state, and step size.

`ODEProblem` is another abstract contract. Any concrete physical or mathematical problem must provide its derivative, dimension, and variable names.

### Derived classes and `override`

RK4 implements the stepping contract:

```cpp
class RK4Method : public StepMethod {
public:
    std::vector<double> step(/* arguments */) const override;
};
```

- `: public StepMethod` means `RK4Method` inherits the public interface of `StepMethod`.
- `override` asks the compiler to verify that the signature really overrides a virtual base method.

Always prefer writing `override` for overridden methods. If a parameter type or `const` were accidentally different, the compiler would report the mistake.

The problem class in `main.cpp` similarly inherits from `ODEProblem`:

```cpp
class SimpleHarmonicOscillator : public ODEProblem {
    // implements computeDerivative, dimension, and variableNames
};
```

### Runtime polymorphism in this program

`ODESolver` stores base-class references:

```cpp
const ODEProblem& problem_;
const StepMethod& method_;
```

When it executes:

```cpp
y_ = method_.step(problem_, t_, y_, h_);
```

C++ dispatches the call to the actual object's implementation. In this run:

- `method_.step(...)` calls `RK4Method::step(...)`;
- calls to `problem.computeDerivative(...)` inside RK4 reach `SimpleHarmonicOscillator::computeDerivative(...)`.

This design is flexible. A new method such as `EulerMethod` can implement `StepMethod`, or a new physical system can implement `ODEProblem`, without rewriting `ODESolver`.

## 8. How the classes collaborate

```text
main
 │
 ├── creates SimpleHarmonicOscillator ──implements──> ODEProblem
 ├── creates RK4Method                 ──implements──> StepMethod
 │
 ├── gives both to ODESolver
 │       │
 │       ├── asks RK4Method for each next state
 │       └── RK4Method asks the problem for derivatives
 │
 └── gives the completed trajectory to CSVWriter
         └── writes t,x,v rows to a file
```

Each class has one main responsibility:

| Class | Responsibility | Does not need to know |
|---|---|---|
| `SimpleHarmonicOscillator` | Define the oscillator equations | How RK4 works or how files are written |
| `RK4Method` | Calculate one RK4 step | Which specific physical system it receives |
| `ODESolver` | Control time stepping and collect history | RK4's internal formula or CSV format |
| `CSVWriter` | Format and write results | How the trajectory was calculated |

This separation makes the code easier to extend, test, and reason about.

## 9. The complete runtime logic

### Step 1: Parse command-line arguments

`main` starts with defaults:

```cpp
double omega = 1.0;
double t_end = 20.0;
double h = 0.01;
std::string output = "../output/SHO_solution.csv";
```

It walks through `argv`, compares option names with `std::strcmp`, and converts numeric strings with `std::strtod`.

### Step 2: Construct the collaborating objects

```cpp
SimpleHarmonicOscillator problemSHO(omega);
RK4Method rk4;
std::vector<double> y0 = {1.0, 0.0};
ODESolver solver(problemSHO, rk4, y0, 0.0, h);
```

The initial state means `x(0) = 1` and `v(0) = 0`.

### Step 3: Solve until `t_end`

`ODESolver::solve` first records the initial condition:

```cpp
systemHistory.push_back({t_, y_});
```

It then advances while the current time is less than the requested end time. If the normal step would overshoot the end, it shortens the last step.

One call to `advanceStep` does two things in order:

```cpp
y_ = method_.step(problem_, t_, y_, h_); // calculate next state
t_ += h_;                                // move the clock forward
```

The state must be calculated using the old time before time is incremented.

### Step 4: Understand one RK4 step

For an ODE `dy/dt = f(t, y)`, RK4 samples four slopes:

```text
k1 = f(t,       y)
k2 = f(t + h/2, y + h*k1/2)
k3 = f(t + h/2, y + h*k2/2)
k4 = f(t + h,   y + h*k3)
```

It then takes a weighted average:

```text
y_new = y + h*(k1 + 2*k2 + 2*k3 + k4)/6
```

That is exactly the sequence in `RK4Method.cpp`. RK4 does not contain the oscillator equation. Instead, each slope comes from:

```cpp
problem.computeDerivative(t, y)
```

For the harmonic oscillator, the dynamically selected implementation returns:

```cpp
return {y[1], -omega_ * omega_ * y[0]};
```

which is the vector form `{dx/dt, dv/dt} = {v, -omega²x}`.

### Step 5: Write the output

The trajectory type is long, so `ODESolver.cpp` gives it a local alias:

```cpp
using Trajectory =
    std::vector<std::pair<double, std::vector<double>>>;
```

Its structure is:

```text
vector of time points
└── pair
    ├── double: time t
    └── vector<double>: state y at that time
```

`CSVWriter` writes the header `t,x,v`, then uses structured binding:

```cpp
for (const auto& [t, y] : trajectory) {
    // t names the pair's first item; y names its second item
}
```

`const auto&` lets the compiler infer the types, prevents modification, and avoids copying each trajectory entry.

## 10. Building and running the program

From the `Transonic_Flows/Bondi` directory:

```bash
cmake -S . -B build
cmake --build build
```

CMake requires C++17 and creates the executable from the four `.cpp` files listed in `CMakeLists.txt`.

Run it from the build directory so the default relative output path points to `Bondi/output`:

```bash
cd build
./rk4_solver
```

Or supply settings explicitly:

```bash
./rk4_solver \
  --omega 2.0 \
  --t_end 10.0 \
  --h 0.005 \
  --output ../output/my_solution.csv
```

The program accepts these options:

| Option | Meaning | Default |
|---|---|---:|
| `--omega` | Oscillator angular frequency | `1.0` |
| `--t_end` | Final simulation time | `20.0` |
| `--h` | Time-step size | `0.01` |
| `--output` | CSV output path | `../output/SHO_solution.csv` |

## 11. Important C++ details visible in the repository

### Namespaces

Standard-library types have the `std::` prefix:

```cpp
std::vector<double>
std::string
std::ofstream
```

This avoids collisions with names from the program or other libraries. The project does not use `using namespace std;`, which is a good practice, especially in headers.

### Exceptions

If the output file cannot be opened, `CSVWriter` reports failure with:

```cpp
throw std::runtime_error("Could not open file: " + filename_);
```

The current `main` does not catch this exception, so the program terminates and prints an error. A future improvement could catch `const std::exception&`, print a friendly message, and return a nonzero exit code.

### Ownership and references

References express non-ownership in `ODESolver`, but C++ references do not automatically track object lifetime. This is efficient and appropriate here, but the programmer is responsible for ensuring the referenced objects stay alive.

### The compiler-generated special methods

Most project classes do not declare copy constructors, move constructors, copy assignment, move assignment, or destructors. The compiler-generated versions are sufficient because their owned data uses RAII types such as `std::string` and `std::vector`.

This follows the **Rule of Zero**: when possible, design classes so resource-managing members handle copying, moving, and destruction, avoiding hand-written special methods.

## 12. Design observations and possible improvements

The code is intentionally small and teaches a sound separation of responsibilities. A few limitations are useful learning opportunities:

1. `ODEProblem::dimension()` is defined but never used. The solver could verify that `y0.size()` and every derivative vector match the declared dimension.
2. The command-line parser silently ignores unknown or incomplete options and does not reject `h <= 0`. Input validation would prevent infinite loops and confusing results.
3. `solve` changes `h_` when shortening the final step. Reusing the same solver afterward would retain that shorter step. A local `stepSize` could avoid changing the configured value.
4. `computeDerivative` receives `t`, but the harmonic oscillator does not use it because this system is autonomous. Naming it without using it may produce a compiler warning under stricter flags.
5. The long trajectory type is aliased only in `ODESolver.cpp`. A shared, well-named type alias could make the public interfaces easier to read.
6. `SimpleHarmonicOscillator` currently lives in `main.cpp`. Moving it to its own header and source file would be useful if other executables or tests needed it.

These are not reasons to discard the design. They are natural next steps as a teaching example grows toward production-quality code.

## 13. Exercises

### Exercise 1: Add a constructor declaration and definition

Move the `CSVWriter` constructor implementation out of the header.

In `CSVWriter.hpp`, keep only:

```cpp
explicit CSVWriter(const std::string& filename);
```

In `CSVWriter.cpp`, add:

```cpp
CSVWriter::CSVWriter(const std::string& filename)
    : filename_(filename) {}
```

`explicit` prevents an unintended implicit conversion from `std::string` to `CSVWriter`.

### Exercise 2: Add Euler's method

Create `EulerMethod.hpp` and `EulerMethod.cpp`. Derive from `StepMethod` and implement:

```text
y_new = y + h*f(t, y)
```

Then replace `RK4Method rk4;` with an `EulerMethod` object. `ODESolver` should require no changes; this demonstrates polymorphism.

### Exercise 3: Add a new ODE problem

Implement exponential decay:

```text
dy/dt = -lambda*y
```

Derive a class from `ODEProblem`, return dimension `1`, and use `{"y"}` as the variable names. The RK4 and CSV classes should require no changes.

### Exercise 4: Add validation

Make the `ODESolver` constructor reject:

- `h <= 0`;
- a state vector whose size differs from `problem.dimension()`.

Throw `std::invalid_argument` with an informative message.

### Exercise 5: Observe constructors and destructors

Temporarily add messages to the constructors and destructors of several classes. Run the program and record their order. Remove the messages afterward so numerical output stays clean.

## 14. Summary: the logic behind the design

The central design idea is to separate things that may change independently:

- The **problem** knows the equations.
- The **step method** knows the numerical algorithm.
- The **solver** knows how to advance time and store history.
- The **writer** knows how to save results.
- `main` configures and connects all these pieces.

Headers publish the contracts between those pieces. Classes keep state together with behavior. Constructors establish valid initial state. Destructors make cleanup deterministic. Abstract base classes and virtual methods let different implementations obey the same contract. References avoid unnecessary copying and express that the solver borrows its strategy and problem objects.

That combination is the real lesson of this repository: C++ syntax is being used to make responsibilities, ownership, lifetime, and extension points explicit.
