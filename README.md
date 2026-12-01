# nlobk
NLOBK solver

Reference: H. Mäntysaari and T. Lappi, Phys.Rev. D93 (2016) no.9, 094004 and Phys.Rev. D91 (2015) no.7, 074016

Note that this (semi)actively developed version may contain some untested code, is not guarnateed to agree with the published results...

## Building

Requires CMake, a C++ compiler and GSL.

```
mkdir build && cd build
cmake ..
make
```

The executable is `build/bin/nlobk`.

## Usage

```
nlobk -ic PARAM 0.2 1 0 -order nlo_resum_dlog_slog -rc smallest -maxy 10 -output out.dat
```

`nlobk -help` prints a short summary of the options. An initial condition (`-ic`) is required.

### Command line parameters

| Parameter | Description | Default |
|---|---|---|
| `-ic PARAM Qs0^2 gamma ln(e_c)` | MV^gamma initial condition, `N(r) = 1 - exp[-(r^2 Qs0^2)^gamma / 4 * ln(1/(r Lambda_QCD) + e_c e)]`. `Qs0^2` in GeV^2. | — |
| `-ic FILE filename` | Read the initial condition from a file with two columns: `r` [GeV^-1] and `N(r)`. Lines starting with `#` are ignored. Values outside the tabulated range are frozen (N=0 below, N=1 above). | — |
| `-order ORDER` | Evolution kernel, see below. | `nlo_resum_dlog_slog` |
| `-maxy Y` | Evolve up to rapidity `Y`. | 10 |
| `-x0 x0` | Bjorken x at the initial condition (y=0). Only written to the output file header, does not affect the evolution. | 1 |
| `-output filename` | Output file. Written also after every rapidity step, so partial results survive an interrupted run. | `output.dat` |
| `-rc SCHEME` | Running coupling scheme for the LO kernel: `balitsky`, `parent`, `parent_beta` (parent dipole, beta term explicit), `smallest`, `fixed`, `guillaume` (1708.06557). | `balitsky` |
| `-nlorc SCHEME` | Running coupling for the alpha_s^2 terms: `smallest`, `parent`. | `smallest` |
| `-resumrc SCHEME` | Running coupling in the resummation factors: `smallest`, `parent`. | `smallest` |
| `-Ksub K` | Constant `K_sub` in the single log resummation. | 0.65 |
| `-nf Nf` | Number of quark flavors (0, 3, 4 or 5). | 3 |
| `-alphas_scaling C^2` | Scale factor `C^2` in the argument of the running coupling, `mu^2 = 4 C^2 / r^2`. | 1 |
| `-ln_alphas_scaling lnC^2` | As above, but give `ln C^2`. | 0 |
| `-mcintpoints N` | Number of Monte Carlo points in the NLO (K2, Kf) integrals. | 1e5 |
| `-nolimit` | Do not force the amplitude to stay in `[0,1]`. | limited |
| `-dndy` | Print dN/dy at the initial condition and exit. | off |

Note: fixed coupling must be used for both the LO and NLO terms, otherwise the program refuses to run. `-nlorc` has no `fixed` option, so `-rc fixed` currently also requires setting `RC_NLO = FIXED_NLO` in [src/nlobk_config.cpp](src/nlobk_config.cpp).

### Evolution kernels (`-order`)

| Value | Kernel |
|---|---|
| `lo` | LO BK |
| `lo_resum_dlog` | LO BK with double log resummation |
| `lo_resum_dlog_slog` | LO BK with double and single log resummations |
| `nlo` | Full NLO BK (K1, K2, Kf), no resummation |
| `nlo_resum_dlog` | NLO BK with double log resummation |
| `nlo_resum_dlog_slog` | NLO BK with double and single log resummations (aliases: `nlo_with_resum`, `nlo_with_resummation`) |
| `lo_kcbk` | LO BK with the kinematical constraint (KCBK), arXiv:1708.06557 Eq. (165). The equation is nonlocal in rapidity, so it is solved with explicit Euler steps of size `dy = 0.05` instead of the adaptive Runge-Kutta solver. |

### Compile-time settings

Numerical settings that have no command line option (r grid `MINR`, `MAXR`, `RPOINTS`, integration accuracies, ODE solver step and tolerances, Lambda_QCD, fixed coupling value, ...) are set in [src/nlobk_config.cpp](src/nlobk_config.cpp).

## Output format

The output file uses the same format as rbk and AmplitudeLib. After `#` comment lines describing the setup:

```
###minr
###r multiplier (r_{i+1}/r_i)
###number of r points
###x0 (set with -x0)
###y_0
N(r_0, y_0)
N(r_1, y_0)
...
###y_1
...
```

The r grid is logarithmic, `r_i = minr * multiplier^i`, in GeV^-1.
