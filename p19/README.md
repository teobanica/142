# Bistochastic chirps at 19

Run `sh check.sh` for the exact enumeration. For GNU g++ with two threads use `CXX=g++ OPENMP=-fopenmp OMP_NUM_THREADS=2 sh check.sh`. The reference output is sorted because threads may find the four survivors in different orders. Run `sh check.sh quick` for the independent Python check of the four exceptions only. Use Python 3.9+ with assertions enabled. The programs generate all inputs.

The statement at 19 applies to bistochastic matrices equivalent to the Fourier matrix. It requires no classification of arbitrary Butson matrices of degree 19. For the normalized chirp with columns permuted by r, finite order is equivalent to r being affine. The integrality of the first four traces suffices. The first three allow the four additional centered permutations in the paper.

## Enumeration

The first trace forces a translation, a unique fixed point, or exactly m moved points. The first class needs no calculation. In the last class translate the support to have sum zero and retain bijections which use every displacement up to sign once. In the unique-fixed-point case move it to zero. The second trace implies AB=0 in the notation of the paper. Inversion exchanges A and B, so we may assume A=0.

For p congruent to 3 modulo 4 the nonzero squares Q and their negatives partition the nonzero field elements. Write S=r(Q), and T for the negative complement of S among the nonzero elements. Conjugating r by dilations preserves A=0. The possible image sets in each dilation orbit are hS and hT with h a square. Keep the smallest bitmask among these sets. Every permutation of interest is represented, with ties permitted. Write f(x)=r(x), g(x)=-r(-x) on Q. For each chosen set enumerate bijections f onto S and g onto T separately. Match complementary ternary displacement counts and equal values of the sum of x^2 times the image, which enforces A=0.

The program tests every match by counting ordered pairs of equal total exponent in each bin. For survivors it enumerates closed walks up to length four in the field and uses the binomial expansion after eliminating the last cyclotomic coefficient. At p=19 there are 2,734 retained sets. Of 465,797,570 matches, 42 survive the second trace and 21 the third. Only the 17 dilations other than the identity survive the fourth. From 490,432 candidates with nine moved points, none survives the second trace. The 7 and 11 runs are controls. Counts on the first side are for the retained sets, without orbit weights.

There are at most 9! stored half permutations per image set. The counters are unsigned 64-bit, bounded by 18! in the centered first case and 19! for all permutations. Walk counts through length four are at most 19^4. After eliminating the last coefficient, each binomial sum is bounded by 19^4 times 2^18 and is formed using signed 64-bit arithmetic. The program does not use floating point tests.

The independent Python script recomputes the first four trace valuations by powers of the matrix over the integral cyclic group ring. It also checks closure of the four examples under inversion and exchange of the square classes. At 19 the required thresholds are 9, 18, 27, 36. The four examples have valuations 9, 18, 27, 18.
