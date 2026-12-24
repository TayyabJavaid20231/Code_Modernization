# nsCouette ports

This project ports the standard isothermal Fortran nsCouette solver, which simulates incompressible flow between rotating concentric cylinders. It includes a serial C11 port, a serial C++20 library and executable, and a distributed C++20 solver that uses MPI and Kokkos for CPU parallelism.

- [C11 serial solver](nscouette_c/README.md)
- [C++20 serial solver and library](nscouette_cpp/README.md)
- [MPI/Kokkos solver and library](nscouette_modern/README.md)

Each solver's README provides build instructions and a local `tc0042` example.

## Upstream attribution

These ports derive from the original Fortran nsCouette repository. The reference revision used for the port is `353b87d6c96f14ac874e57bf5ef38d10ced0a38b`. [Original nsCouette repository](https://gitlab.mpcdf.mpg.de/mjr/nscouette)

If you use these ports in research, please cite the original nsCouette paper by Jose Manuel López, Daniel Feldmann, Markus Rampp, Alberto Vela-Martín, Liang Shi, and Marc Avila (2020). *nsCouette – A high-performance code for direct numerical simulations of turbulent Taylor–Couette flow*. *SoftwareX*, 11, 100395. [Paper DOI](https://doi.org/10.1016/j.softx.2019.100395)

The upstream Fortran and derived solver source files carry GPL-3.0-or-later notices. [License text](nscouette/License.txt) · [Citation metadata](CITATION.cff)
