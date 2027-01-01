# Reproducing the checks

Run the commands from the repository root. The window, far phase, marked center, opposite direction, signed path, rough rectangle, shared label and coupled phase checks need NumPy. The other Python scripts use the standard library. Use Python 3.10 or newer with assertions enabled. The layer, marked center and coupled phase checks also need Clang or GCC with C11 and signed `__int128` support. Each compiles and runs a temporary executable locally.

## 1. Lean

The [toolchain](lean-toolchain) specifies Lean 4.36.0. The [Lake configuration](lakefile.toml) pins [Mathlib at fc4f59e](https://github.com/leanprover-community/mathlib4/tree/fc4f59e577feb1a4956671bc04ac18aaaf8cd842). With Elan and Git available, use

```sh
lake exe cache get
lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=131072 DyadicChecks.lean
lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=131072 TranslationChecks.lean
lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=131072 ResidualChecks.lean
lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=131072 ArcChecks.lean
lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=131072 UnitaryChecks.lean
lake env lean -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=131072 EvenChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 OccupancyChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 EvenTailChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 CriticalChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 AbsoluteChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 RankChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 FiberChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 CellChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 WindowChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 FarPhaseChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 BlockChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 MatrixChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 DriftChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 BaseChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 EscapeChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 RegionChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 EllipseChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 GroupedChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 SiftedChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 RestrictionChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 MomentFloorChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 OddFactorChecks.lean
lake env lean -j1 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 SignCostChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 RectangleChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 SynchronizedChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 MidpointChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 CompositeChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 EvenDeterminantChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 JointChannelChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 CornerChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 FixedCornerChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 PrimeGridChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 BidirectionalChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 PeriodicCenterChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 PrimePathChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 SignedPathChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 SevenPointChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 RoughRectangleChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 OriginVarianceChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 LongWalkChecks.lean
lake env lean -j1 -M 3072 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 SaturatedChecks.lean
lake env lean -j1 -M 1536 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 CoupledPhaseChecks.lean
lake env lean -j1 -M 1536 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 AlignedStepChecks.lean
lake env lean -j1 -M 1536 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 DegreeTraceChecks.lean
lake env lean -j1 -M 1536 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 AsymmetricChecks.lean
lake env lean -j1 -M 1536 -DautoImplicit=false -DrelaxedAutoImplicit=false --tstack=32768 WalkNormChecks.lean
```

The initial dependency checkout and cache download require network access. The local check for this release used an existing build of that pinned Mathlib revision with the same compiler and flags. A fresh download has not been tested.

[DyadicChecks.lean](DyadicChecks.lean) contains 33 lemmas. The file ends with an axiom report for each. On the tested build the reports used at most `propext`, `Classical.choice` and `Quot.sound`.

| Prefix | Count | Scope |
| --- | ---: | --- |
| `hh_` | 12 | Algebraic inequalities, telescoping with assumed layer bounds and an exact integer sum |
| `ps_` | 10 | Finite sums, counting fibers, dilations and numerical margins |
| `cb_` | 11 | Clipping, bounds for finite coefficient sets and scalar implications |

The Lean statements take their hypotheses as arguments. For example, `hh_total` evaluates a table and `hh_contribution` uses bounds on successive layers. The file contains no formal proof of the required prime distribution estimates.

[TranslationChecks.lean](TranslationChecks.lean) has 18 further finite lemmas with the same axiom reporting. These include the sign and size of the balanced product multiplier, the first signed digit, fourth powers, stability of a sum of squares, the bounded ramp, the limiting moment equations at the chosen tilt, and scalar margins. The analytic identities and limiting estimates are written arguments.

[ResidualChecks.lean](ResidualChecks.lean) has 14 lemmas with individual axiom reports. These cover the change of cutoff, the centered second moment, the correction moments, a finite Cauchy–Schwarz inequality and numerical implications.

[ArcChecks.lean](ArcChecks.lean) has 10 lemmas for the exponent margins, rounding on the periodic part of an orbit, the comparison of extra factors, the overlap count and scalar implications.

[UnitaryChecks.lean](UnitaryChecks.lean) has 10 lemmas including the cancellation for odd numbers of blocks, the two-block value, the range of the remaining modulus and Euler factor identities.

[EvenChecks.lean](EvenChecks.lean) has 11 lemmas on local coefficients, the cost of the negative test, squared norms, bilinear exponents, reflection, the size of an exceptional set and the final margin.

[OccupancyChecks.lean](OccupancyChecks.lean) has 13 lemmas. They include the first-draw recurrence, nonnegativity of the last-draw weights, the upper bound one and vanishing when too many labels remain, for all finite sets of labels and all ranks. The file also checks complementation and the scalar corrections.

[EvenTailChecks.lean](EvenTailChecks.lean) has 17 lemmas including the charge to complementary subsets, the two-divisor window, a finite Cauchy–Schwarz step, short-list rounding and the exponent margins.

[CriticalChecks.lean](CriticalChecks.lean) checks 14 finite lemmas. These include the two inverse maps for the block membership patterns, their weights, the alternating signs of the Bonferroni errors, the support inequality and the comparison at one shift.

[AbsoluteChecks.lean](AbsoluteChecks.lean) checks 16 finite lemmas including Cauchy–Schwarz with different tests at the two ends, the cost of two local classes, the threshold for shared primes and the exponent margins.

[RankChecks.lean](RankChecks.lean) checks 17 finite lemmas on the scalar integral kernels, the geometric ratio, weighted centering, the two-group inequality, the extra coefficient in the lower estimate and the clipped-vector errors.

[FiberChecks.lean](FiberChecks.lean) checks 19 finite lemmas on the weighted row bound, the energy remainder, a weighted mean square, the sign constraint, the eight-factor formula and constants.

[CellChecks.lean](CellChecks.lean) checks 17 finite lemmas including the lcm grouping equivalence, the projection identity in a finite probability space, the nonnegative diagonal, the conditional maximum and the product constraint.

[WindowChecks.lean](WindowChecks.lean) checks 23 finite results, including the two-group allocation for an arbitrary list of cells, deletion of factors, the sizes used in the convolution and completion estimates, the two projection bounds and the nonlinear energy term.

[FarPhaseChecks.lean](FarPhaseChecks.lean) checks 17 finite steps for the far phase estimate. They include equality of sums of two powers, the sign of the common-period product, the cone inequalities and the exponents in the bilinear and density estimates.

[BlockChecks.lean](BlockChecks.lean) checks 22 finite steps for the deletion theorem and upper bound, including the possible residual letters, moment polynomials, the pointwise clip, square completion and numerical implications.

[MatrixChecks.lean](MatrixChecks.lean) checks 24 finite steps, including the binary carries for a triple of cross differences, projection inequalities, a quartic majorant and both numerical implications.

[DriftChecks.lean](DriftChecks.lean) checks 11 finite identities and implications for the smooth correction, the variance, the lower bound and cyclic counting.

[BaseChecks.lean](BaseChecks.lean) checks 19 finite implications including local survival factors, the class projection, the loss for a subset, the variance of the two orbit values and the numerical criterion.

[EscapeChecks.lean](EscapeChecks.lean) checks 19 finite identities and inequalities for the class factors, projection, rescaled clip, elimination of the unknown mean and numerical criteria.

[RegionChecks.lean](RegionChecks.lean) checks 26 finite identities and inequalities in the two cutoff ranges, the level multiplicity bound, the support calculation and the mixed mean square.

[EllipseChecks.lean](EllipseChecks.lean) checks 24 finite identities and inequalities for the weighted projections, the ellipse, the linear and quartic tests, and numerical margins.

[GroupedChecks.lean](GroupedChecks.lean) checks 23 elementary identities, exponent inequalities, the single-interval formula and constants for the shift range up to exponent $6/11$.

[SiftedChecks.lean](SiftedChecks.lean) checks 24 finite identities and inequalities for the congruence on a class, the local factors, variation, centering and numerical consequences of the mixed law.

[RestrictionChecks.lean](RestrictionChecks.lean) checks 20 finite steps for the two-frequency gap, the period projection, the weighted sum of squares and the exceptional shifts.

[MomentFloorChecks.lean](MomentFloorChecks.lean) checks 23 finite inequalities and identities for the binary decomposition, local products, class normalizations, moment supports and numerical implications.

[OddFactorChecks.lean](OddFactorChecks.lean) checks 24 finite steps including reindexing by an involution, even-factor cancellation, the sign on three factors, grouping the factors, the mixed diagonal and the spectral comparisons.

[SignCostChecks.lean](SignCostChecks.lean) checks 23 finite identities and inequalities for deletion sums, the five-factor mass, parity balance and the integral bound. All files report only axioms from the same list above. The analytic distribution arguments are written proofs.

[RectangleChecks.lean](RectangleChecks.lean) checks five finite steps in [the factor rectangle argument](FACTOR_RECTANGLES.md). They cover the half penalty, pruning by degree, a double count of stars and two sufficient conditions for a complete bipartite subgraph.

[SynchronizedChecks.lean](SynchronizedChecks.lean) checks eight finite steps for [the two tables](SYNCHRONIZED_TABLES.md). They cover the cost of deletions on trimmed lists, counting list products, the low-degree cost, projections, type selection, the reflected sum and difference, doubling a gap and excluding interchanged summands on separated intervals.

[MidpointChecks.lean](MidpointChecks.lean) checks ten finite steps in the [ordinary midpoint calculation](ZERO_TRANSLATION.md). These include the incompatibility of the old classes on the diagonal, the change of center, the local factor, centering and correction terms, the dual cancellation, the row determinant identity and its threshold.

[CompositeChecks.lean](CompositeChecks.lean) checks fourteen finite steps in the [composite determinant argument](COMPOSITE_COLUMNS.md) and the [logarithmic variant](LOG_MARK.md). These include the short-factor correction, both thresholds, the product expansions, the exact cancellation for equally marked triples and the four-factor requirement. The estimates for the three-factor remainder are paper arguments.

[EvenDeterminantChecks.lean](EvenDeterminantChecks.lean) checks eleven finite steps in the [even determinant calculation](EVEN_DETERMINANT.md), including the complementary pair formula, the change of coordinates, the defect and chord inequalities, and the failure threshold.

[JointChannelChecks.lean](JointChannelChecks.lean) checks fifteen finite steps for the [two directions](JOINT_CHANNELS.md) and [parity example](JOINT_PARITY.md). They include the two differences of a positive part, complementation, the two-profile inequality, the residual window, the joint product bound and the arithmetic of the parity perturbation.

[CornerChecks.lean](CornerChecks.lean) verifies sixteen finite results. These include the two origins of a rectangle, the residue identities, the degree cancellation, the finite weighted inequality for a shared root, and the factor of four under a support constraint. The [asymptotic count](THREE_CORNERS.md) and [extension to arbitrary trees](PRIME_TREES.md) are written arguments.

[FixedCornerChecks.lean](FixedCornerChecks.lean) checks twenty more finite results, including the three integer degree inequalities, the price of an overlap, and scalar steps in the [equality argument](CORNER_STABILITY.md).

[PrimeGridChecks.lean](PrimeGridChecks.lean) checks twenty-one finite implications, including the loss from the extra factor in switching, the two center identities, the square estimate, and the scalar packing bounds.

[BidirectionalChecks.lean](BidirectionalChecks.lean) contains twenty-four finite results, including the small-radius case of the polygon argument, reduction to its boundary, the prime comparison, and the identities at four origins.

[PeriodicCenterChecks.lean](PeriodicCenterChecks.lean) contains twenty-eight results. In particular, the Hermitian operator inequality is proved for an arbitrary complex inner product space. The arithmetic checks cover the weighted two-record estimate, the three supports, the marked cost and the final positive margin.

[PrimePathChecks.lean](PrimePathChecks.lean) has twenty-five results on the minimum, imaginary parts, real and complex matrix tests, Bernstein coefficients and subdivision, the numerical margin and partner selection.

[SignedPathChecks.lean](SignedPathChecks.lean) has twenty-six results covering the extra orientation, the sign diagonal, the two radial parameters, the endpoint bounds, the density exponents, the two numerical lower bounds and a switch of paired indices.

[SevenPointChecks.lean](SevenPointChecks.lean) has twenty-nine results on the two certificates for directed edges, including a bound for any finite sample with explicit errors. It imports only Init. [RoughRectangleChecks.lean](RoughRectangleChecks.lean) has twenty-nine results on the selection, loss and discrepancy inequalities, including the binary uniqueness used to keep the measured entry out of the prediction rule. The arithmetic limits are proved in the notes.

[OriginVarianceChecks.lean](OriginVarianceChecks.lean) has thirty-three results, including a finite weighted variance comparison, the interval multiplier, the linear lower bound with errors, both pairs of margins and the local square identities.

[LongWalkChecks.lean](LongWalkChecks.lean) has 37 results. They include a finite maximal bound with the length chosen separately at each point, interpolation from the second and eighth moments, weighted transfer, density margins, and the sieve square diagonal. The spectral, prime distribution and asymptotic estimates are written arguments.

[SaturatedChecks.lean](SaturatedChecks.lean) checks 34 finite results on the radius, the cubic estimate, the energy comparison, the two charges at a shared center, the loss from using both signs and the final thresholds. The prime spectrum estimates and limits are separate.

[CoupledPhaseChecks.lean](CoupledPhaseChecks.lean) proves 21 finite statements including the conditional projection, the two-step update, averaging the charges and the symmetric vertex coefficients. The integer tables, word limits and prime estimates are outside Lean.

[AlignedStepChecks.lean](AlignedStepChecks.lean) proves 22 finite lemmas for the projection inequality, divisor capacities, repeated edges, a geometric multiplier, and bounds for every choice of two and three signs. The sieve estimates and spectral limits are written proofs.

[DegreeTraceChecks.lean](DegreeTraceChecks.lean) covers 23 finite statements about the degree factors, repeated positions, costs of the prime weights, completion of the square and the density limit. The asymptotic trace and transfer statements are separate.

[AsymmetricChecks.lean](AsymmetricChecks.lean) checks 22 finite steps including the diagonal decomposition, the two column costs, spacing of the stops, truncation and the common exponent bound. The sieve estimates and limit arguments for [marked paths](ISOLATED_MARKS.md) remain separate.

[WalkNormChecks.lean](WalkNormChecks.lean) checks 27 finite statements about [the joint estimate](PRIME_WALK_NORM.md), including the covariance subtraction, quadratic bound and numerical tail. The analytic proof and the integer matrix certificate are separate.

## 2. Independent clipping and shifted examples

```sh
python -B check_clipping.py
python -B check_shifts.py
python -B check_deletion.py
python -B check_residual.py
python -B check_arcs.py
python -B check_unitary.py
python -B check_even.py
python -B check_occupancy.py
python -B check_even_tail.py
python -B check_critical.py
python -B check_absolute.py
python -B check_rank.py
python -B check_fibers.py
python -B check_cells.py
python -B check_window.py
python -B check_far_phase.py
python -B check_block.py
python -B check_matrix.py
python -B check_drift.py
python -B check_base.py
python -B check_escape.py
python -B check_region.py
python -B check_ellipse.py
python -B check_grouped.py
python -B check_sifted.py
python -B check_restriction.py
python -B check_moment_floors.py
python -B check_odd_factors.py
python -B check_sign_cost.py
python -B check_marked.py
python -B check_rectangles.py
python -B check_synchronized.py
python -B check_midpoint.py
python -B check_composite.py
python -B check_even_determinant.py
python -B check_joint_channels.py
python -B check_corners.py
python -B check_fixed_corners.py
python -B check_prime_grids.py
python -B check_bidirectional.py
python -B check_periodic_spectrum.py
python -B check_prime_paths.py
python -B check_signed_paths.py
python -B check_rough_rectangles.py
python -B check_origin_variance.py
python -B check_long_walks.py
python -B check_saturated.py
python -B check_coupled_phases.py
python -B check_aligned_steps.py
python -B check_degree_trace.py
python -B check_asymmetric.py
python -B check_walk_norm.py
python -B check_marked_center.py
```

Expected output includes

```text
Periodic lower bound > 1.2784733159593
Clipping intercept > 0.0340367, slope > 0.400274
Gram subsets 8192 difference sets 2036
fiber counts, dilation, signed shifts and margins checked
Ramp and Haar constants enclosed. Local factors checked through W = 210.
Tilted moments checked. At r = 1024 the threshold exceeds 0.41153.
Deleted signed differences in finite Fourier test: 18
Balanced words, lengths 2 through 11: 39466
Residual lower > 0.0340617, upper cost < 0.0335018
Fourth moment threshold > 0.42618185, positive correction > 0.84500224
Signed fourth moments through N = 18, prime projections checked: 544
Both complementary thresholds checked
Gauss traces through q = 75, CRT residue tests: 15120
Orbit rounding through q = 210, determinant fibers through q = 45
Prime-power block identities through n = 60000
Powerful modulus pairs: 7355
Signed four-power weights through N = 22
Signed conductor decompositions: 3919
Two unitary tests by complete local periods: 52
Signed residue norms for odd q through 159: 2960
Pair reflection and signed square with integer heights through 16383
Exact collection and complement identities: 2296
Profile constants through rank 128
Conditional sieve checks over a full period: 160
Rational strip exponents and decay rate 1/2448 checked
Even strip identities: 7962
Pairs of balanced divisors: 1988952
Compatible divisor lists in complete periods: 696
Support exponent in (0.086071332055, 0.086071332056)
Three-divisor factorizations: 127825
Signed square over complete period: 529200
Sieve checks with normalized unit classes: 2496
Rational rate checks: 9/2551, 9/250
Products with a selected full prime power: 59080
Local progressions and penalties: 5932
Crossed square and test products: 2100
k  mass interval  tail interval  mixed upper  self upper
6 0.051215778723 0.051215778724 0.038594287605 0.038594287606 0.343918269 0.681038233
10 0.009453931640 0.009453931641 0.007512223450 0.007512223451 0.152929791 0.305282459
20 0.000162515976 0.000162515977 0.000130007702 0.000130007703 0.020155587 0.040309863
Integral block tests: 94
Eight-factor contribution > 0.000228458761
Cross square threshold > 11.155633375023
Eight-block identities 1225 including triple crossings 700
Simultaneous energy identities 81
Cross-band deletion checks through length 40
Exhaustive checks at period 24 on 23205 odd classes
Full interval masks 65442 with positive correction 65441
Periodic part > 1.278488746030 correction > 0.001194748848
Mass > 0.015136685862 slope gain > 0.005245975564
Total > 1.279683494878 pair mean > 0.933109904599
Signed fourth moment > 0.432085294706
P at 0.432 > 0.000017461742
Single band masks 8878 with positive correction 1233
Single band total > 1.302762072769 pair mean > 0.609614892209
Direct subset check 45 positive windows and 18 density cells
Singleton < 0.000141022354 clipping < 0.000152942340
Central mass > 0.002644333897 share > 0.502379779162
Full mass > 0.001658569718 share > 0.501408863011
Joint lower > 0.039163425759 deletion cost < 0.033314843757
Directions 3185 plus 1314 near the real axes
Word boxes 18836 at 0.35435
Record vertices 11 cones 90 normalized diagonal > 0.0007
Cross 312 within 288 triple cases 4 separated signs 2510
Fourth coefficient > 1.4068200329 square cost > 0.9895713025
Upper cost < 0.0140867545 signed threshold > 3.9538093281
Positive squares > 4.0671530741 8.2686885280 4.2026454824
Cross rows checked 8190
Mean square > 2.0665040307 Rayleigh bound > 3.8241059125
Failure forces U2 > 11.2261352139 U4 > 302.7978318504
Cost < 0.0233340832 permitted margin > 25.369
Cost < 0.0225371391 permitted margin > 24.820
Odd squarefree denominators 830 orbit sum > 1.0030886610
Density variance > 0.0390939721 drift > 0.0784294403
Modulus 31, orbit sizes [5, 5, 5, 5]
Conditional unit classes checked 496
Nonzero exponent classes > 1.2437344452 variance > 0.0005872779
Sifted threshold > 13.0809660131 at P = 0.00385 > 13.0000534377
Oriented table tests 144
Local means 1040
Nonzero shift penalty > 3.6915359713
Inverse coefficient > 1.0823496132 budgets > 0.3833018498 0.3974624179
Fourth moment vertices 9 equality vertices 1
Spectral vertices 13 equality vertices 2
GCD tests 48020
Reciprocity tests 9954
Complete periods 7, length 27720
J < 0.395564804, r < 0.48955946
Without energy > 0.0636090960
Linear bound > 0.0635528418
Quadratic bound > 0.0624894196
Conditional lower limit > 0.0295161418
Deleted-shift margin > 0.0302379418
Range 1 vertices 12 at one 0
Range 2 vertices 15 at one 2
Range 3 vertices 8 at one 1
Determinant tests 26406 full part exceeds gcd 3546
Hecke inversion tests 6400, column squares 24
J < 0.382476497, r < 0.48822932
Lower bounds > 0.0684881273 0.0684229025 0.0672855568
Conditional margin > 0.0343862025
Two congruences 3708 unit factors 944
Order tests 1395 translated arrays 18
Lower margin > 0.147255705359
Upper offset < 0.0312452623
Conditional P > 0.113219005359
Deleted-shift allowances > 0.002791437774 0.116010443134
Ramanujan expansions 5040 restricted period means 576
Local valuation tests 3625 frequency gaps 1681
Dyadic translated convolutions 25
Binary reductions 1588 direct unit classes 266
Period 120 lower sums 1.278463108310 1.635895084790
Sifted threshold > 14.39587674 eigenvalue > 4.27672767
U2 U4 U6 U8 > 12.64877487 415.63957083 12116.78713566 207319.48731828
Conditional P bounds > 0.06305765 0.07493803
Reflection checks 4002 mixed diagonal 2
Signed subset checks 29580 factor merges 22640
Balanced odd coefficients 2 -6 20 -70
Five-factor row identity and merging costs checked
0.00626596849 < five-factor cost < 0.00626596890
Reduced phases 6400 direct projections 160
Cell numerator 144291273797 comparison mass > 0.565329
Lower margin > 0.1971287826 and upper offset < 0.0302903708
Conditional P > 0.1630920826
Marked U2 U4 U6 U8 > 13.38338723 482.84387847 15835.49578537 386300.20003622
```

[The clipping script](check_clipping.py) checks small periodic orbits by enumeration. For the larger product it groups contributions by least common multiple, truncates nonnegative terms and rounds down with integers. It uses rational comparisons for the final constants. [The shift script](check_shifts.py) exercises finite examples, including floating-point tests. These examples do not test a limit over primes or the compactness argument.

[The deletion script](check_deletion.py) uses rational intervals for the exponential and logarithm, exact Fourier polynomial multiplication for a small prime sample and enumeration of balanced signed binary words. These finite checks do not estimate the off-diagonal sum as the interval grows.

[The residual script](check_residual.py) checks the new margins with rational Taylor bounds, expands finite local products both directly and by divisors, counts signed orbit energies and verifies the prime projection inequality on small moduli. It compares the signed fourth moment with an independent convolution of shifted prime indicators. These checks do not establish the missing asymptotic upper bounds.

[The arc script](check_arcs.py) checks the thresholds with rational Taylor bounds and tests the Gauss sum factors on several real characters by exact traces. It enumerates residue fibers and compares squared discrepancies with the rounding bound for odd and even denominators. The checks do not evaluate any asymptotic zero-density theorem.

[The unitary divisor script](check_unitary.py) uses exact coefficients of logarithms of primes to compare two divisor expansions. It also checks the modulus parametrization in both directions, the multiplicity of signed four-power shifts and the conductor expansion for finite prime progressions. It does not test the asymptotic size of the even-factor correlation.

[The composite transfer script](check_even.py) compares the Ramanujan expansion with an independent enumeration of local periods and checks the signed orbit bound. It uses artificial additive integer heights in place of logarithms for the exact finite reflection and signed-square identities. The analytic error terms in the transfer are outside the scope of these tests.

[The even-layer script](check_even_tail.py) uses exact rational bounds on logarithms, integer block heights, subset enumeration, short prime-factor lists and a complete-period comparison. It checks the finite identities and costs used for the truncation. The asymptotic estimates are outside its scope.

[The critical interval script](check_critical.py) encloses the support exponent with rational arithmetic and compares direct enumeration with membership patterns for three unitary divisors. It also checks the signed square against its density expansion and compares a sieve over unit classes with truncated inclusion-exclusion. These finite checks do not evaluate the large-sieve remainder.

[The absolute truncation script](check_absolute.py) checks both exponential rates by rational arithmetic, counts products with a selected prime-power block, tests the sieve in the free variable and verifies the two-test inequality on finite arrays. It imports three helpers from the critical interval script. These checks do not bound the size of the implicit constants.

[The rank script](check_rank.py) encloses the mass of each even rank through 20, the omitted square mass and the two vector error constants. The output sample includes three rows of the table. The script uses integers and rational intervals for the reciprocal sums, the tail integrals, the Machin formula for $\pi$, the logarithms and the square roots. It imports the logarithm bounds from the critical interval script. The asymptotic identifications of the constants are separate written arguments.

[The fiber script](check_fibers.py) verifies the lower sum for the eight-factor integral by rational arithmetic, including its normalization and the resulting threshold. It imports bounds from the critical interval and rank scripts. It also checks the eight-block identity on integer samples, the energy decomposition on finite arrays and the shift counts through length 40.

[The center script](check_cells.py) verifies the periodic estimate in [the cell calculation](CELL_PERIOD.md). It uses nonnegative integer coefficients rounded down, with independent direct enumeration on a smaller period. It imports the order and prime helpers from the clipping check, the logarithm interval from the critical check and formatting and rounding helpers from the rank check.

[The window calculation](check_window.py) uses NumPy for the fixed-width integer tables. It checks the two capacity profiles, enumerates small subsets to check the transfers and bounds both corrections with common outward rounding. It uses exact fractions for the final bounds in [the tail calculation](WINDOW_TAIL.md).

[The binary pressure check](check_far_phase.py) uses NumPy to generate and verify integer bounds on the transfer operator. The one-sided word counts, two-record calculation and their relation to [the far phase estimate](FAR_PHASE.md) are explained in [Binary Pressure](BINARY_PRESSURE.md). The counts of boxes may depend on which valid directions the floating proposals select.

[The full block check](check_block.py) enumerates marked pairs, triple cancellations and separated four-power frequencies. It checks the exponential moment polynomials and uses rational bounds for all constants in [the upper estimate](BLOCK_UPPER.md).

[The matrix check](check_matrix.py) verifies the neighbor formula on small blocks, bounds the limiting mean square of the local factor with positive integer tables, and certifies the constants in [the sparse test](SPARSE_TAIL.md).

[The density check](check_drift.py) evaluates reduced orbit moments by cyclic convolution of integer digits and exact divisor subtraction. It includes direct enumeration at small denominators and certifies the positive coefficient of the [fourth moment drift](DENSITY_DRIFT.md).

[The starting class calculation](check_base.py) verifies the unit choices and the conditional second moment on small moduli. It obtains a strict variance contribution from modulus 31 using a positive integer table and verifies the [sifted criterion](SIFTED_BASE.md).

[Exact translation and cutoff tests](check_escape.py) verify the orientation of the two tables, local averages, the completed square and interval bounds for the two [rescaled tests](RESCALED.md).

[Rational vertex enumeration and period tests](check_region.py) check the exponent maxima independently, the common divisor estimate and the finite divisor-pair counts used in [the two-cutoff theorem](DIVISOR_REGION.md).

[Rational interpolation and polynomial bounds](check_ellipse.py) certify the integral, two intercepts and the Bernstein coefficients in [the new lower bound](ELLIPSE.md).

[Grouped frequency checks](check_grouped.py) verify the exponent regions, the role of the full part on level primes, Hecke polynomial identities and the constants in [the longer interval test](LONGER_INTERVAL.md).

[Fixed-class and translation checks](check_sifted.py) test the two simultaneous congruences, the unit overlap proportion, the residue count for a free exponent and the numerical bounds in [the mixed comparison](SIX_MARGINS.md).

[Restriction checks](check_restriction.py) use rational arithmetic to test the Ramanujan expansion, its projection on a residue class, the two local root patterns, the frequency gap and a convolution of translated differences.

[Moment floor checks](check_moment_floors.py) test binary reductions, the class projection against direct enumeration, the thirteen-prime lower sum, and the necessary bounds on four even moments.

[Odd factor checks](check_odd_factors.py) test reflection, overlap, the signed subset sum on partitions, the balanced coefficients and the three-block grouping. The example polynomial density tests finite identities only.

[Sign cost checks](check_sign_cost.py) verify the grouping identity and enclose the five-factor integral using exact rational simplex moments and a geometric remainder.

[Marked cell checks](check_marked.py) compare prefix sums with direct rational sums on 160 small grids, check the reduced phases and reproduce the large grid and numerical bounds. The numerical implications assume the analytic estimates in the [working draft](MARKED_MARGINS.md). This addition has no Lean checks.

[The factor rectangle script](check_rectangles.py) checks two sets of sieve parameters with integer upper sums and outward bounds on logarithms. In millionths, the untrimmed and retained lower bounds are 213947 and 13926 for the first row, 7792 and 2792 for the second. It also runs small finite consistency tests. These calculations do not verify the analytic inputs in [the shifted sieve](MARKED_SIEVE.md) or [the parity construction](MARKED_PARITY.md).

[The two-column script](check_synchronized.py) reuses the rectangle script's integer logarithm bounds and upper sums. It reports lower bounds of 171073, 76421 and 988 millionths for [the three sieve calculations](TWO_COLUMN_SIEVE.md) and checks 729 small incidence examples. The checks do not verify the distribution inputs, the asymptotic uniformity, or the conclusion of the midpoint problem.

[The ordinary midpoint script](check_midpoint.py) checks the sieve margins 213947 and 46946 in millionths, the local prime factors, three small complete-period Gram matrices and 1024 examples of the row determinant identity. It imports the rational arithmetic from the rectangle script. Neither the script nor the finite Lean checks verify the asymptotic steps of [the sampling estimate](MIDPOINT_SAMPLING.md) or [the construction](SAME_CELL_TABLES.md).

[The composite column script](check_composite.py) imports the same rational arithmetic. It bounds the four-factor cost above by 2179 millionths and the one-sided coefficient below by 228099 millionths. It checks 18816 divisor examples, including repeated factors, and 1296 two-row determinants. The [analytic comparison](COMPOSITE_COLUMNS.md) and the proposed signed lower bound are outside these checks.

[The even determinant script](check_even_determinant.py) verifies the outward bounds for [both parameter choices](EVEN_SIEVE.md#6-reproducible-bounds) using integers and fractions. It checks 17550 four-block profiles and 1296 matrix identities. It imports the rectangle arithmetic. Neither this script nor the finite Lean checks establish the sieve distribution estimates or the sought determinant lower bound.

[The two-direction script](check_joint_channels.py) imports the earlier interval routines. It uses integer and rational arithmetic for the [marked square](MARKED_SQUARE.md), three limiting profiles, and 18564 sorted sextuples. It verifies bounds on the numerical coefficients. The prime distribution estimates and the limiting-table argument are outside these finite checks.

[The corner script](check_corners.py) checks 5460 separated signed digit strings and 5832 finite instances of the weighted inequality. At $X=65536$ and $W=6$ it enumerates 5709 prime roots, 1999 spaced triples, and 773 triples for which the two origins and the remaining corner are composite. It recomputes the count from all eligible integers, checks stationarity, and checks both subtracted counts. The finite identities allow any positive scale and the script takes $12/11$. This experiment tests the identities only.

[The fixed-modulus calculation](check_fixed_corners.py) checks all four rows of the [table](FIXED_CORNERS.md#1-results). It uses exact rational comparisons and integer upper rounding for the order sums. Its last column bounds only the local factors.

[The grid calculation](check_prime_grids.py) reuses the outward logarithms and integral sums from [the rectangle calculation](check_rectangles.py). It verifies a sieve margin greater than 0.179, tests the classification of orders at five choices of the parameter, counts finite blocks, and verifies both [sample product tables](GRID_TABLES.md#4-two-finite-examples).

[The opposite direction calculation](check_bidirectional.py) checks five supporting inequalities for the doubling map, the 348 boundary rectangles, two sieve parameter ranges, the local factors and the example with 16 different origins. It imports the trigonometric bounds from [the far phase check](check_far_phase.py) and the order sum from [the fixed corner check](check_fixed_corners.py). The final rational lower bound before rounding is 0.072108996.

[The periodic spectrum calculation](check_periodic_spectrum.py) verifies the entropy slope on 8192 intervals, the two record bounds by 896 rational comparisons, the final constants and a finite four-prime example.

[The prime path calculation](check_prime_paths.py) verifies the matrix in 1,211 final cells at depth at most 11. It computes a lower bound of 1.012411 for the sixth moment of the local orbit means, gives the margin 13906309/125000000 and tests all 70 path positions in a three-prime example. Run the opposite direction calculation for the input polygon and earlier constants.

[The signed path calculation](check_signed_paths.py) bounds the fourth moment of the local orbit means by 1.112476, verifies the two margins and checks 5,238 final cells for the mixed signs. The three-positive test gave 1,492,275 final cells at depth at most 26. It includes its own call to the pressure calculation.

[The rectangle calculation](check_rough_rectangles.py) reads the integer tables from the Lean source and checks the two inequalities independently. It checks the example modulo 15 and a small experiment on held-out entries. It also encloses the rough densities and the full mean of the signed divisor sum. The negative part uses the bound from [the marked center check](check_marked_center.py).

[The variance check](check_origin_variance.py) tests the rational bounds, the Ramanujan square on 1,155 residues, the covariance on a small sample and two ways of summing pairs of disjoint exponent sets. The scripts for [the periodic lower bound](check_cells.py) and [the negative cutoff](check_far_phase.py) supply the earlier numerical inputs.

[The long walk script](check_long_walks.py) checks 102 frequency bands, 4,072 periodic samples, 12 sieve squares and 2,304 ordered compositions of signed matching laws. At the [sample of three primes](WALK_TRIPLES.md#4-a-finite-illustration) it enumerates all 70 balanced sites and all 576 ordered matchings.

[The shared label calculation](check_saturated.py) verifies the extra support line and radius, two Bernstein bounds, the five rough layers and the margins. It checks the common-center charges on 1,024 sign and label choices on a cycle.

[The coupled phase driver](check_coupled_phases.py) verifies four pressure directions, the two record matrices on 66 pairs of vertices and eight continuous cost bounds via [sync_entropy.c](sync_entropy.c). It needs NumPy and Clang or GCC with signed 128-bit integers. The maximum record coefficients are 1416847909/3906250000 and 86094797/195312500.

[The aligned step checks](check_aligned_steps.py) cover both lengths of closed walks, 1,125 marked bins, the lower mass of long denominators, finite examples of orthogonality, the signed scalar bounds and the multiplicities for separated digits.

[The degree and rectangle checks](check_degree_trace.py) test the graph bound on 5,712 small instances, all walk shapes up to length ten, the 49 patterns of shared exponents between two rectangles, the local powers and the gap at relative size 0.29.

[The asymmetric checks](check_asymmetric.py) verify the two inequalities on 512 matrices, 458,633 nearest mark deletions, the costs of sharing exponents through four steps and changes of root for all 16 sign patterns at length four.

[The joint walk check](check_walk_norm.py) uses [integer data](walk_form.txt) to test the 51 leading principal minors, 52 row inequalities, 231 polynomial evaluations, a Bernstein bound on the entire frequency region and the tail in [Common lengths](COMMON_LENGTHS.md).

[The marked center calculation](check_marked_center.py) with [its C helper](center_slices.c) uses one enumeration process at a time. The negative-part sum across 578,994,098 sorted cells through order 16 is bounded by 0.211099679. With higher orders the bound is 0.211226857. The combined second moment cost is below 3.047879242. The finite bounds can take several minutes or longer to reproduce. The compiler must support signed 128-bit integers. These programs do not check the analytic estimates.

[The collection script](check_occupancy.py) compares a draw-by-draw recursion on subsets with inclusion-exclusion and with the two short profiles, using rational probabilities. It also integrates the profile polynomials exactly and compares the conditional probabilities used in the sieve argument with enumeration modulo 1155. These checks supply no asymptotic error bound.

## 3. Synchronized layers

```sh
python -B check_layers.py
```

For an additional check against the data source, save the raw [integrals table from Aolin Han's repository](https://github.com/AolinHAN/Linnik-Goldbach-K3/blob/70309482945fc9009e916425d70f4536e67680e5/cert/results/integrals.txt) as `integrals.txt` and run

```sh
python -B check_layers.py integrals.txt
```

The optional argument checks the row parameters and selected fifth-column values in the 104-row table. The source used here has Git blob ID `332656dfde059a570ab8824193a5a44188988868`. The script compares the layer data with the Lean table, bounds the logarithms and square roots for the parameter tests, and runs [the C grid calculation](hermite_entropy.c) with [generated inputs](grid_inputs.py).

Expected lines, in any order, include

```text
Hermite rows: 28 min strict log margin > 1012 * 10^-9
layers: 62 cost: 974207096998 / 10^12, gap: 25792903002 / 10^12
certified residual <= 853900 / 1000000 before angular interpolation
```

The grid calculation uses floating point to choose candidate parameters and integer inequalities to test them. It does not recompute the external simplex integrals. Interpolation to general phase distributions, the estimates in [Analytic inputs](INPUTS.md) and the passage to the fixed split are outside these checks.
