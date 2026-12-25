# Exact Set Cover Benchmark (Python)

`main.py` reads the batch from the single `.in` file in
`MAKEFUN_INPUT_DIR` (fallback `/input`) and writes one answer per
instance to the matching `.out` file in `MAKEFUN_OUTPUT_DIR`
(fallback `/output`). With no input file it falls back to
stdin/stdout. Python standard library only.

## Approach

Per instance, with subsets as Python integer bitmasks:

1. Cheap early exit: greedy cover vs. largest-set-size and packing
   lower bounds.
2. Drop dominated subsets (A subset of B), checking only sets that
   contain A's rarest element.
3. Fractional packing weights by simultaneous dual ascent
   ("waterfill"): element weights grow at rate `deg^-1.25` until a
   set's weight reaches 1, freezing its elements. Every set's total
   weight is at most 1, so the weight of any uncovered remainder
   lower-bounds the sets still needed.
4. Relabel elements by increasing degree, so the lowest set bit of
   an uncovered mask is a minimum-degree branching element.
5. Beam search (width 24, states scored by uncovered weight) for a
   strong upper bound.
6. Exact decision DFS for k = lower bound, lower bound + 1, ...,
   below the upper bound: branch on the minimum-degree uncovered
   element, prune by largest-set sizes, fractional weight, and a
   packing bound (elements no two of which share a set), filter
   candidates by required new coverage and weight, and memoize
   failed uncovered masks.

## Verification (local, Python 3.12)

- Brief sample: `2 / -1` as expected.
- All 4 public examples match the reference outputs exactly
  (practice batch ~0.3-0.7 s locally under shared-CPU load,
  large batch similar; cap is 1.7 s per test).
- Fuzz vs. brute force: 6,000 small instances (U<=14, M<=16,
  including empty, duplicate, and impossible cases) and 400 medium
  instances (U<=22, M<=20) all match.
- Generated profiles (30 instances each) vs. a plain
  greedy + branch-and-bound baseline: size-3 subsets 141 ms vs
  11.8 s, size-5 0.79 s vs 19.3 s, size-8 1.22 s vs 5.9 s,
  chance-12% 0.22 s vs >20 s timeout, U=30/M=50 0.12 s vs 0.70 s;
  answers agree wherever the baseline finished. A mixed batch of
  64 medium instances takes ~0.49 s.
