# Undervisited Radar — Rank the Next Roblox Breakout

Entry for the make.fun competition
**"Undervisited Radar: Rank the Next Roblox Breakout"**
(`u-janzen-madsen-2-undervisited-radar-rank-the-next-3384a9d4`).

The program reads one snapshot of Roblox game records and writes the up to
10 eligible games (under 25,000 visits) most likely to pass 100,000 visits
within the next 30 days, likeliest first.

## How to run

```sh
python3 main.py <snapshot.json> <answer.json>
```

With no arguments it reads the single `*.in` file under `/input` and writes
`/output/<id>.out`, which is how the grader runs it. Python 3.13, standard
library only, no network, deterministic. Runs in ~0.08 s on a 340-game
snapshot (limit: 2 s).

## Design

A breakout needs roughly `(100000 - visits) / 30` new visits a day, while
almost every breakout's current daily level is far below that — so the
signal is the *growth rate* of daily visits, not the level:

1. **Spike filter.** A one-day spike that fades is the big trap. A game
   whose last-7-day log slope is far above its 14-day slope
   (`s7 - s14 > 0.08`), or whose biggest day is > 1.6x its last-3-day mean,
   never broke out in the practice set (0 of ~1000 such games) and gets
   ~zero probability.
2. **Growth projection.** For clean games the median ratio of (future
   30-day average daily visits) / (last-3-day mean) rises steeply with the
   14-day log slope (0.9 at slope ≤ 0, 1.7 at 0.09, 3.6 at 0.15, 6.5 at
   0.25). Projected daily rate = last-3-day mean × R(slope). Favorites
   share and session length multiply R as staying-power priors
   (favorites ≥ 7% and sessions ≥ 15 min each roughly double the median).
3. **Breakout probability.** `P = Phi((log(projected) − log(needed/day)
   − 0.2) / 0.6)` — a lognormal spread around the median projection.
4. **New launches** (≤ 4 days of history) are judged by their launch day
   instead (600–1500 visits on the last day → P = 0.16), since their future
   is a launch ramp, not a continuation.
5. **Week gate.** A week where nothing breaks out has *no* clean
   established game with a 14-day slope ≥ 0.09 at all (0 in all three
   practice no-breakout weeks, vs 5–40 in breakout weeks). With none, the
   answer is the empty list, which scores 1 on a no-breakout week.
6. **List length.** Picks are the highest-P games above 0.10, at most
   `round(0.7 × sum of P)` of them (max 10): short lists on quiet weeks,
   where extra picks only dilute the score, full lists on viral weeks.

## Dev score

Measured with the kit's own `grade-local` (and reproduced by the local
checker formula) on the 13 public examples:

| example | score | picks | breakouts |
|---------|-------|-------|-----------|
| ex1     | 1.000 | 1     | 1         |
| p01     | 0.613 | 2     | 2         |
| p02     | 0.613 | 2     | 2         |
| p03     | 0.765 | 3     | 3         |
| p04     | 0.485 | 4     | 5         |
| p05     | 0.637 | 4     | 4         |
| p06     | 0.448 | 6     | 7         |
| p07     | 0.486 | 7     | 15        |
| p08     | 0.727 | 10    | 14        |
| p09     | 0.697 | 10    | 16        |
| p10     | 1.000 | 0     | 0         |
| p11     | 1.000 | 0     | 0         |
| p12     | 1.000 | 0     | 0         |

**Mean dev score: 0.729.** All 12 practice snapshots pass the 0.4 bar
(9 of 12 pass 0.6); the brief example scores 1.0. Naive baselines on the
same examples: top-10 by last-day visits 0.054, top-10 by last-3-day
visits 0.039. Leave-one-out re-tuning of the four grid-searched parameters
gives a mean of 0.708, so the result is not a sharp overfit peak.

Remaining misses are mostly the cases the brief says are unpredictable:
flat games that only start rising after the snapshot, and new launches
whose launch ramp is not yet visible.
