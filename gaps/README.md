# Gap obstructions

Run `sh check.sh` or `python3 -B atlas.py` from this directory, using Python 3.9 or later. Both quick and full tests run the same calculation. Arithmetic is by fractions and integers. The script tests the formulas for the scaled Schur complement over the rationals in 90 cases before computing the prime exclusions.

For each of the two parities c and both possible values of e the calculation checks every nonempty subset of the indices 1,...,5+e. The distance from m is 2a-e. For each subset the script takes the gcd of the reduced numerators of the sampled determinants and removes prime divisors too small to be eligible. In the block lines it reports c, e, the distances, the reduced gcd when it exceeds one and its factorization by trial division. The last line indicates the sole remaining pattern with the required congruence. The obstruction gives necessary conditions and makes no assertion of realizability.
