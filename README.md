# l-equipe
Lyapunov exponents quantifying information production by entropy

## Tests

The computation core (neuron models, network dynamics, ONS orthonormalization,
Lyapunov analysis) has a unit-test and golden-regression suite in `tests/`
that needs only GSL:

    cd tests
    make check    # unit tests + bitwise diff of deterministic scenario output vs golden/expected.txt
    make bench    # performance scenario (N=200, K=50, Lyapunov exponents)

The full `LEquipe` binary additionally needs netcdf and the legacy netcdf C++
API (`brew install gsl netcdf netcdf-cxx` on macOS/Homebrew), then `make` at
the repo root.
