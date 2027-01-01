# Correlation functions on arbitrary time contours in PMR quantum Monte Carlo

Code and data for the paper *Quantum Monte Carlo for Correlation Functions on Arbitrary Time Contours* by Itay Hen
(manuscript in preparation).

The paper writes susceptibilities, multipoint Matsubara correlators, real-time response and out-of-time-order correlators
as sums over the closed walks of the permutation matrix representation (PMR), with one divided difference of the
exponential function per straight leg of the time contour. This repository holds the simulation codes at the versions
used, the commands and seeds of the runs, the raw output, and the scripts that turn it into the figures.

## Contents

| Folder | Purpose | In the paper |
|---|---|---|
| `upmr/` | Imaginary-time simulations: closed-walk code [upmr-qmc](https://github.com/itay-hen/upmr-qmc), commit `70c1a20`; benchmark data are left out | Sec. IV |
| `contour/` | Simulations that sample contour weights: [pmr-contour-correlators](https://github.com/itay-hen/pmr-contour-correlators), commit `95873d0`, with one addition: `--guide cuts` and `--cut-moduli`, which sum the moduli of the single terms over the cuts | Sec. V C |
| `fig2_linear/` | Linear response of the 2D transverse-field Ising model: runs, raw data, critical-field fits, figure | Fig. 2 |
| `fig3_fig4_multipoint/` | Three- and four-point functions of the same model: run script and model files | Figs. 3 and 4 |
| `fig5_average_phase/` | Average phase after each analytic sum, with exact references and an independent enumeration | Fig. 5 |
| `fig6_real_time/` | Real-time and out-of-time-order correlators of spin chains, with exact references | Fig. 6 |
| `checks/` | Contour formula against exact matrix exponentials for thermal, real-time and tilted legs; `two_modes/`: susceptibilities from divided differences term by term and with auxiliary hop times, against exact diagonalization; `sign_change/`: four-point ratios of a two-level system | Secs. IV, V A, App. B |

**Status of `fig3_fig4_multipoint`:** the production runs are in progress. Their data and the figure script will be added
when the runs are complete.

`fig5_average_phase/wphase.cpp` is a stand-alone program for this one measurement: an importance sum over closed walks
that separates the levels of analytic averaging. It is not part of either simulation code. `fig5_average_phase/contour_code_check/` repeats the ten-spin values with the contour code: the two-time function agrees within errors of 2 to 30 percent, whereas the runs for the out-of-time-order correlator do not converge beyond t = 0.25 at this length.

## Build and test

    make                                 # C++17 compiler
    pip install -r requirements.txt      # numpy, scipy, matplotlib
    make test                            # comparisons with exact results, several minutes

`make test` checks the simulation codes against exact diagonalization and enumeration, and the contour formula against exact
matrix exponentials.

## Reproduce the figures

From the recorded data, in under a minute:

    make figures

The figures are written into the folders as PDF files. To repeat the simulations themselves (each script takes the number
of workers as its argument, and `run.py` skips every run whose output exists):

    cd fig2_linear          && python3 run.py 7
    cd fig3_fig4_multipoint && python3 run.py 7
    cd fig6_real_time       && python3 run.py 7
    cd fig5_average_phase   && c++ -O3 -march=native -std=c++17 -o wphase wphase.cpp && bash production.sh 6

`fig2_linear/extra_L32/` holds additional runs with independent seeds that test the statistical errors. The first line of
every raw file is the command that produced it, with the program path of the original run.

## License

MIT, see `LICENSE`.
