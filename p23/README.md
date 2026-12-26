# Symmetries of bistochastic chirps at 23

Use `sh check.sh` for the computation with a C++17 compiler and Python 3.9 or later. Set `CXX=g++ OPENMP=-fopenmp OMP_NUM_THREADS=2` to parallelize the support test. Use `sh check.sh quick` to verify just the four exceptions to the three-trace test.

The calculation concerns normalized quadratic chirps V(r) in the Fourier class. The only possible nonaffine permutations giving finite order at 23 have a unique fixed point and trivial stabilizer under affine conjugation and inversion. The unrestricted case of such asymmetric permutations is open.

After the first trace, the constant-displacement case gives translations. For a single fixed point put it at zero. If r has nontrivial symmetry, the following four families cover all possibilities. Each family is tested separately, allowing overlaps.

0. A dilation of order 11 commutes with r. On the two square classes r is multiplication by two nonzero elements in the same class, each different from one. These conditions give a permutation with only zero fixed, and each displacement up to sign occurs exactly twice.
1. The dilation by -1 commutes with r. Assign the images of 1,...,11 and use their negatives for the opposite points. Use each nonzero image up to sign and each nonzero displacement up to sign exactly once.
2. The permutation r is an involution. Pair the nonzero points, again using each displacement up to sign exactly once.
3. The map x -> -r(x) is an involution. Each of its transpositions (i,j) contributes two copies of the displacement i+j. Each fixed point i contributes 2i. Thus its nonzero fixed points occur in opposite pairs. Choose any subset of the 11 pairs first, then pair all remaining points.

Case 4 handles every permutation with exactly 11 moved points and each nonzero displacement up to sign occurring once. Translate the support to have sum zero, then choose its least bitmask under all nonzero dilations. For each retained support enumerate bijections using displacements up to sign without repetition and fix all other points.

In every case the first column counts the candidates from the first trace with these conventions. The program applies the necessary product condition AB=0, counts second-trace bins modulo 23, then evaluates the third trace exactly using the binomial expansion in powers of w-1. There are 23^3 ordered triples. The binomial sums are bounded in absolute value by 2^22 times 23^3 and use signed 64-bit arithmetic. The number of assignments in the largest unpruned family of odd permutations is at most 2^11 times 11!, and the centered support branch visits at most 2694 times 11! full permutations. For the other two matching branches at most 2^11 times 21!! choices suffice. All counters are unsigned 64-bit.

The only nonaffine three-trace survivors are four explicitly listed two-slope permutations. An independent Python routine raises the chirp matrix to successive powers in the integral group ring, recovering the first four valuations 11, 22, 33 and 22. The last required threshold is 44.
