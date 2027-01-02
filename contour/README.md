# pmr-contour-correlators

Correlation functions on arbitrary time contours by permutation-matrix-representation (PMR) quantum Monte Carlo, for
Hamiltonians of spins/qudits, fermions and bosons:

    T = factor * Tr[ ... O_2 e^{C_2 H} O_1 e^{C_1 H} ] / Z,      any complex C_1, C_2, ...

Matsubara functions, Kubo (integrated) susceptibilities of any order, real-time and Keldysh functions, driven response and
out-of-time-order correlators are all contour files for the same program.

The Hamiltonian classes, updates, thermal weights and divided-difference kernels are those of
[upmr-qmc](https://github.com/itay-hen/upmr-qmc) (commit `01aa7fa`), copied unmodified into `upmr/`. New here are
`contour.hpp` (the sum over cuts on a closed walk), `contour.cpp` (driver and sampling weight) and the tests.

## Build and run

    make                                        # C++17
    make test                                   # needs Python 3, numpy, scipy

    ./contour --pauli tests/models/tfim3.txt --pobs A=tests/models/A3.txt --pobs B=tests/models/B3.txt \
              --beta 0.8 --contour examples/two_time.con --scan t=0.1,0.2,0.3

`./contour --help` lists the options. Models and observables use the two input formats of upmr-qmc: Pauli strings
(`coef  i P  j P ...`, 1-based), or `--spec` files for general models (see `tests/models/mixed.spec`: fermions, a spin 1 and
a boson). Observables may be diagonal, off-diagonal, or both.

## Contour files

Lines are read in the order in which the factors act on the state, so the first line is the rightmost factor of the trace.

| line | meaning |
|---|---|
| `contour NAME` | starts a contour; a file may hold several |
| `leg C` | e^{C H}: `-i*t` forward, `i*t` backward, `-beta` thermal, `i*t-beta` backward joined to thermal |
| `op A` | the operator A |
| `leg C int A:w B:v ...` | A, B, ... integrated along the leg, A acting first, each with a factor e^{w z} |
| `factor c` | multiplies the result |

Expressions use numbers, `i`, `pi`, `beta`, parameters from `--set` or `--scan`, and `+ - * / ( )`.
In an integrated leg, z runs along the straight line from 0 to C, so

    leg C int A:w   =   int_0^C dz e^{w z} e^{(C-z) H} A e^{z H},

and several operators are integrated over 0 < z_1 < z_2 < ... (along the line). Two consequences:

* `int_0^beta dtau` is `leg -beta int A` with `factor -1`; the Matsubara factor e^{i w tau} is the frequency `-i*w`.
* on a forward leg z = -i s, so a drive e^{-i W s} is the frequency `W`, and `int ds` gives a factor `i` per operator.

`examples/all_kinds.con` holds a three-point Matsubara function, first- and second-order Kubo response, two-time,
regularized, out-of-time-order, driven and Keldysh contours. Averages are not connected: subtract disconnected parts yourself.

## Method

On a closed walk with energies E_0, ..., E_q, a leg between nodes i and j contributes the divided difference
e^{C[E_i, ..., E_j]}. Diagonal operators contribute their values where legs meet; off-diagonal operators replace Hamiltonian
hops, as in upmr-qmc; an operator integrated along a leg extends the node list of that leg. All ways of cutting the walk into
legs are summed with their signs by carrying one number per node through the contour, with storage linear in q and a cost quadratic in q (the number of Taylor steps per leg grows with q).

`--guide contour` (default) samples walks with

    |W_thermal| + sum_k mu_k |sum over cuts of contour k|.

The first term gives Z and keeps every thermal walk reachable; the mu_k are tuned before the measurement so that all terms
get a similar share. The updates of upmr-qmc act as proposals, corrected by one further acceptance test, so none of them had
to change. `--guide thermal` samples the thermal weight alone, which suits imaginary-time contours.
`--origin sum` also averages the contour weight over the q cyclic positions at which the trace can be opened. This costs a
factor of about q per evaluation and raises the average phase.

`--flip P` (default 0, off) makes each proposal, with probability P, one spin-flip cluster draw of upmr-qmc
(`upmr/flip_cluster.hpp`: lift the closed word to event times, one draw, reinstall) and otherwise the usual thermal kernel.
The choice is random with fixed probabilities, so the proposal stays reversible for the thermal weight, which the
acceptance test requires. It needs a two-level spin with a single-spin hop and stops with an error otherwise. A cluster draw
changes much of the walk, so its acceptance falls at long real times; the last lines of the output give the number of
flip proposals and their acceptance. Output without `--flip` is unchanged.

## Output

    RESULT name  Re error  Im error  phase p error

`p` = |sum W| / sum |W| is the average phase of the contour weight. It falls exponentially with time and system size:
summing the cuts softens the real-time phase problem, it does not remove it. When `p` is not well above its error, the
result is not usable. Errors are jackknife errors over bins, with the autocorrelation correction of upmr-qmc
(`upmr/bin_error.hpp`). With `--guide thermal` real-time estimators have heavy tails and single-run errors can be too small;
compare several seeds.

## Tests

`tests/quadrature.py` checks the definition of integrated legs. `tests/run_tests.py` compares eight contours on three models (two and three spins with complex and multi-hop observables;
fermions coupled to a spin 1 and a boson) with dense matrix exponentials (`tests/contour_ed.py`, which uses neither walks nor
divided differences): first by exact enumeration of closed walks, then by Monte Carlo with both guides.

The same script runs the two spin models with `--flip 0.3` and `--flip 0.7` (contour guide). In addition, 24 seeds
(100 to 123) with `--flip 0.5` and `--flip 0.9` on the two-spin model (40000 sweeps) and `--flip 0.5` on the three-spin model
(20000 sweeps), with both guides and the seed scatter as the error, gave a largest deviation of 2.6 standard errors in
156 comparisons with the dense reference. On the three-spin model at t = 0.3, 56% of the flip proposals were accepted.

## License

MIT (`LICENSE`), except `upmr/divdiff.hpp`, which is CC BY 4.0 (see its header).
