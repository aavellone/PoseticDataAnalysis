# poseticDataAnalysis 2.0.0

## New functions

* `POSetFromCover()` builds a poset from a cover matrix (the edges of the Hasse diagram).
* `POSetFromDominance()` builds a poset from a dominance matrix.
* `FirstOrderDominanceAnalysis()` performs a first order dominance analysis between groups of
  statistical units.

## Breaking changes

* The separation, fuzzy separation and fuzzy in-betweenness functions (`ExactSeparation()`,
  `BuildBubleyDyerSeparationGenerator()`, `LexSeparation()`, `FuzzySeparation()`,
  `FuzzySeparationMinMax()`, `FuzzySeparationProbabilistic()`, `FuzzyInBetweenness()`,
  `FuzzyInBetweennessMinMax()`, `FuzzyInBetweennessProbabilistic()`) now take the requested types
  as a single character vector `types` instead of `type, ...`. When `types` is omitted only
  `"symmetric"` is computed (in 1.1.1 omitting the type was an error). Calls with a single type,
  also written as `type = "..."`, keep working; calls passing several types as separate arguments,
  e.g. `ExactSeparation(p, NULL, "symmetric", "vertical")`, must be rewritten as
  `ExactSeparation(p, types = c("symmetric", "vertical"))`.
* `OptimalBidimensionalEmbedding()` has a new argument `lpomStrategy` in third position, before
  `output_every_sec`. Calls passing `output_every_sec` by position must now name it. With the
  default `lpomStrategy = "absolute"` the results are the same as in 1.1.1.
* `BLSDominance()` returns different values for incomparable pairs:
  * up to 1.1.1 these entries were transposed (the value in `[a, b]` was the estimate for
    `b <= a`); this has been fixed, so that, as in `ExactMRP()`, `[a, b]` estimates the
    probability that `a` is less than or equal to `b`;
  * the new argument `type` selects the formula. The default, `"absolute"` (Equation 13' in
    Brueggemann et al., 2003), is a different formula from the one used up to 1.1.1, which is now
    available, with the corrected orientation, as `type = "relative"` (Equation 13).
* `CrownPOSet()` lists the elements in a different order (`a1, b1, a2, b2, ...` instead of
  `a1, a2, ..., b1, b2, ...`). The poset is the same, but rows and columns of the matrices
  computed from it are in a different order.
* `POSetMeet()` and `POSetJoin()` return `NA` instead of `""` when the meet (join) does not exist.
* The Bubley-Dyer sampler has changed: with the same seed, `LEBubleyDyer()`, `BubleyDyerMRP()`,
  `BubleyDyerEvaluation()`, `BubleyDyerSeparation()` and the corresponding generators produce
  different samples from version 1.1.1, so results obtained with 1.1.1 are not reproduced number
  by number.

## Deprecated

* `ExactMRP()` now returns the matrix as `$mrp`, the same name used by `BubleyDyerMRP()`.
  `$MRP` and `[["MRP"]]` still return the matrix, with a deprecation warning issued once per
  session; the alias will be removed in a future release.

## Other changes

* `BidimentionalPosetRepresentation()` has a new argument `lpomStrategy` (last position);
  with the default the results are the same as in 1.1.1.
* `BuildBubleyDyerSeparationGenerator()`: `seed` now defaults to `NULL` (random seed), as in
  `LEBubleyDyer()` and `BubleyDyerMRPGenerator()`.
* Bubley-Dyer generators use 64-bit seeds: seeds above 2^53 can be passed as strings of decimal
  digits, and the seed actually used is stored in the slot `seed` of the returned object, so that
  a run started with a random seed can be reproduced exactly.
* `FuzzySeparation*()` and `FuzzyInBetweenness*()` also accept a logical dominance matrix (e.g.
  the output of `DominanceMatrix()`), with the same results as the corresponding 0/1 matrix; in
  1.1.1 this was an error.
* Error messages coming from the C++ code are now reported in full.

## Bug fixes

* `IsExtensionOf()` returned `FALSE` when the two posets listed their elements in a different
  order.
* `IncomparabilitySetOf()` returned wrong results.

## Documentation

* `BidimentionalPosetRepresentation()`: the description of the returned value now matches the
  actual output (`lossValue`, `variablesPriority`, `representation`).
* `OptimalBidimensionalEmbedding()`: the returned value is now fully documented
  (`bestVariablesPriority` was misspelled).
* `FuzzyInBetweenness*()`: the documentation now states correctly that the intermediate element
  is indexed by the third dimension of the returned arrays.
