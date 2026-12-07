# Contributing to Nonlinear Coupled Oscillators (`nco`)

Thank you for your interest in contributing to `nco`! We welcome bug reports, feature suggestions, documentation enhancements, and code contributions.

## Development Setup

### Prerequisites

- C++17 compiler (GCC $\ge 9.0$ or Clang $\ge 10.0$)
- CMake $\ge 3.16$
- GNU Scientific Library (GSL) development headers (`libgsl-dev` on Debian/Ubuntu, `gsl` on Homebrew)
- Python $\ge 3.8$ (for running integration and golden regression tests)

### Build and Test

```bash
# Configure build with tests enabled
cmake -B build -DCMAKE_BUILD_TYPE=Release -DNCO_BUILD_TESTS=ON

# Compile with all cores
cmake --build build -j

# Run the complete test suite
ctest --test-dir build --output-on-failure
```

## Contribution Guidelines

### 1. Maintain Legacy Parity
`nco` provides drop-in compatibility executables with legacy research scripts. Any modification to shared functions must NOT break existing golden tests:
- Legacy output filenames and six-decimal number formatting (`format_double()`) must remain untouched.
- Bit-identical numerical output is strictly asserted in `ctest` for all 13 legacy golden cases.

### 2. Code Style
- We follow modern C++17 conventions.
- Formatting is defined in `.clang-format` (4 spaces, 100 character limit).
- Avoid raw pointer memory management; prefer RAII and standard containers.
- Public headers belong in `include/nco/` within the `nco` namespace.

### 3. Adding New Oscillator Models
When introducing a new dynamical model:
1. Extend `Model` enum in `include/nco/config.hpp`.
2. Add any model parameters to `ModelParameters` in `include/nco/config.hpp`.
3. Implement the right-hand-side equations in `src/models.cpp` (`model_rhs`).
4. Implement observable transforms, random initial state generation, and state perturbation in `src/models.cpp`.
5. Add CLI flag aliases in `src/cli.cpp`.
6. Add unit tests in `tests/unit_tests.cpp` and a golden integration test in `tests/run_golden_tests.py`.

### 4. Pull Requests
- Ensure all tests pass (`ctest --test-dir build --output-on-failure`) before submitting.
- Write clear, concise commit messages explaining *what* was changed and *why*.
- Open pull requests against the `main` branch.
