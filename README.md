[![make.fun](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/AIPRATE/exact-set-cover-benchmark/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/AIPRATE/exact-set-cover-benchmark/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

# Exact Set Cover Benchmark (Python)

For each instance in the batch, find the exact minimum number of subsets
that cover the universe (or -1 when some element is in no subset), as fast
as possible. The program reads the batch from the single file in `/input`
and writes one answer per line to the matching file in `/output`.

## Method

Sets are Python int bitmasks. Per instance:

- Dedupe sets, drop empty ones, force sets that alone cover some element,
  and drop dominated sets (a subset of another set).
- Relabel elements by increasing frequency, so the lowest set bit of the
  uncovered mask is the hardest element to cover.
- Upper bound from a few greedy variants.
- Dual weights by water-filling: raise each element's weight at rate
  `1/sqrt(freq)` until some set's weight sum reaches 1, then freeze that
  set's elements. Every set's weight sum stays at most 1, so the weight
  of the uncovered elements lower-bounds the sets still needed. Weights
  are quantized to integers (scale 4096, rounding down).
- Branch and bound for a cover smaller than the greedy one, branching on
  the rarest uncovered element (with a small lookahead when even that
  element is in many sets). Nodes are pruned by the weight bound, a
  packing bound (elements no two of which share a set), and the sum of
  the largest remaining set sizes; options that cannot lead to an
  improvement are filtered in the parent, and a transposition table
  records the shallowest depth at which each uncovered mask was explored.

Standard library only, single file `main.py`, run as
`python3 -P -s main.py`.
