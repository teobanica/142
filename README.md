# Finite order of bistochastic Fourier matrices

Teo Banica and Santiago Pineda Montoya · Code for Paper II · 26 December 2026

Reproducibility materials for the preprint. DOI: https://doi.org/10.5281/zenodo.25665562

## Manuscript

This folder is named `code142/` in the numbered distribution. It corresponds to `code/` in the paper and the Zenodo release. See [Hexagon 2612.08620v1](https://hexagonmath.org/2612.08620v1) and the [companion paper](https://doi.org/10.5281/zenodo.25665560).

From the parent folder, run `pdflatex 142.tex` three times. The source is self-contained and requires no shell escape. The supplied PDF was compiled with pdfTeX 1.40.26. Different TeX installations can produce different bytes.

The source embeds a copy of the original Content Credentials from the [standalone Zenodo PDF](https://zenodo.org/records/25665562/files/Bistochastic_Fourier_Final.pdf). The file `zenodo-25665562-original.c2pa` in the compiled PDF documents that specific original. It does not sign the recompiled document.

## Reproduction

Extract the archive and open the `code142/` directory beside the manuscript. Run the quick checks or the full calculation from that directory. Keep assertions enabled. Both modes need a POSIX shell, standard command-line utilities including diff, Python 3.9 or newer and a C++17 compiler with 128-bit integer support. The Python programs use the standard library.

```sh
sh check.sh quick
sh check.sh full
```

With GNU C++ and OpenMP, parallel searches can be enabled using the following command.

```sh
CXX=g++ OPENMP=-fopenmp OMP_NUM_THREADS=4 sh check.sh full
```

The finite enumeration through 19 concerns the Fourier equivalence class. At 23 the symmetry and support searches leave the asymmetric case with one fixed point. The tests at larger primes address specific necessary conditions. The general question is Conjecture 8.8.

The quick run constructs all 14,400 labelled bistochastic forms at 5, checks both enumerations through 13, and verifies the individual trace witnesses at 19 and 23. It also tests the short ranges in slopes and support, together with the gap, index, cubic and center calculations. The short range in support ends at 59.

Full CPU mode recomputes the unrestricted relative-permutation tests through 19, the specified searches at 23, the special slope families and the support tests through 101. A surviving mask is a necessary condition only. This paper has no CUDA dependency.

## Files by result

The numbers are those of the accompanying manuscript. Some programs check a formula on a finite sample and some supply a complete finite enumeration. The individual directory guides give the ranges and outputs.

| Source or guide | Items | Calculation |
| --- | --- | --- |
| [chirps.py](chirps.py) | 1.2, 2.2, 2.3 | At 5 the three counts are 14,400 total, 2,400 finite and 720 symmetric. |
| [bistochastic](bistochastic/README.md) | 2.2, 2.3 | Dilation and mixed-moment enumerations at 5, 7, 11, 13 and 17. |
| [p19](p19/README.md) | 2.6 | Four extra centered permutations after three tests, all eliminated by the fourth. |
| [p23](p23/README.md) | 2.7 | Support and symmetry restrictions, with independent trace witnesses. |
| [slopes](slopes/README.md) | 3.4, 3.7 | Two multipliers through 4093 and power graphs through 8191. |
| [support](support/README.md) | 4.7 | Resolvent tests for subsets of degrees through 101. |
| [gaps](gaps/README.md) | 4.3, 4.4, 4.6 | Rational determinants for fixed gaps and possible exceptional primes. |
| [index](index/README.md) | 6.3, 6.4 | Parity determinants and symmetry tests at 23 and 29. |
| [cubic](cubic/README.md) | 7.5 | Small-prime checks for the obstruction to low-degree invariants. |
| [angles](angles/README.md) | 8.6 | Degree restrictions on index-three graphs at 23. |

## Verification

The transcript in [validation/quick.log](validation/quick.log) records a successful quick run of this package on Linux using Python 3.12.16 and GNU C++ 14.2. Other logs in validation are inherited records from the consolidated study. The split was checked with the quick command. The longer searches were not rerun for the split.

[Results.tsv](Results.tsv) maps numbered statements to pages, source lines, explicit references and relevant tests. The entries reproduce the hypotheses as part of each statement. A link to a test does not make an analytical proof depend on the test. The references column records explicit citations and links, not a complete logical dependency closure.

Run the integrity check from the directory containing this README before changing any file.

```sh
sha256sum -c SHA256SUMS
```
