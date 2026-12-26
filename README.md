[![make.fun · u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![rank](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/thanhvu261090/makefun-u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/rank.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)
[![reward](https://make.fun/badge/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/thanhvu261090/makefun-u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499/reward.svg)](https://make.fun/bounty/u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-set-cover-blitz-minimum-subsets-in-least-bce0e499)

# Set Cover Blitz: Minimum Subsets in Least CPU

Exact minimum set cover solver in pure Python (standard library only,
no network). Reads from stdin, writes to stdout.

## Input / output

First line: `T` test cases. Each case starts with `U M`
(universe size `U <= 40`, number of subsets `M <= 64`), followed by
`M` lines, each with `k` followed by `k` element indices in `[0, U-1]`.
For each case it prints the minimum number of subsets whose union is
the whole universe, or `-1` if no cover exists — one answer per line.

Example input:

```text
2
5 4
3 0 1 2
2 2 3
2 3 4
3 0 2 4
4 3
2 0 1
2 1 2
1 0
```

Output:

```text
2
-1
```

## Run

```bash
python3 main.py < input.txt
```

## Algorithm

Subsets are held as Python integer bitmasks. Per case the solver:

1. Drops empty, duplicate and dominated subsets; splits the universe
   into connected components and solves each independently.
2. Computes an upper bound with plain greedy, rarity-weighted greedy,
   a few randomised greedy restarts and destroy-and-repair, stripping
   redundant subsets from each candidate cover.
3. Proves optimality with branch-and-bound: branch on the rarest
   uncovered element, force essential subsets (an element covered by
   exactly one remaining subset), prune with a packing lower bound
   (elements no two of which share a subset each need their own subset)
   and a cardinality bound, skip dominated branch candidates, and
   memoise visited uncovered masks by depth.

The result is always the exact optimum (or `-1` when some element is
in no subset). Only the Python standard library is used; there is no
network access and no file I/O beyond stdin/stdout.

## Why it is fast

The decisive trick is branching on the rarest element: pick the
uncovered element that the fewest subsets can cover, and the search
tree collapses into a narrow fork instead of exploding over all 64
subsets. Combined with the exact reductions (dominated subsets,
forced essentials, component splitting) and the packing lower bound,
most components are settled by proof rather than by enumeration.
Nothing here is a heuristic answer: every printed number is the
proven minimum.

## Verification

- The sample above prints `2` then `-1` under `python3 -P -s main.py`.
- Thousands of random small cases (U up to 14) were checked against a
  brute-force enumeration of all subset combinations.
- Hard random cases at the size limit (U = 40, M = 64, fixed subset
  sizes 3-10 and Bernoulli subsets) solve exactly, typically in about
  a tenth of a second per case.
