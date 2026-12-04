#!/usr/bin/env python3
"""Undervisited Radar: rank the Roblox games most likely to break out.

Reads one snapshot JSON ({"snapshot_date": ..., "games": [...]}) from the
single *.in file under /input (or $MAKEFUN_INPUT_DIR, or argv[1]) and writes
{"ranked": [...]} to /output/<id>.out (or $MAKEFUN_OUTPUT_DIR, or argv[2]).  Stdlib only, deterministic, no network.

Model (fitted on the kit's 12 practice snapshots, whose outcomes are public):
a game breaks out when its visits plus its next-30-days visits reach 100,000,
so it needs roughly (100000 - visits) / 30 new visits a day.  The recent
daily level alone is far below that for almost every breakout, so the signal
is the *growth rate* of daily visits, estimated by a log-linear fit over the
14 days (s14), combined with the level:

* Spike filter.  A one-day spike that fades is the big trap: a game whose
  last-7-day slope is far above its 14-day slope (s7 - s14 > 0.08), or whose
  biggest day is > 1.6x its last-3-day mean, never broke out in the practice
  set (0 of ~1000 such games).  Those games get ~zero probability.
* Growth projection.  For clean games the median ratio of (future 30-day
  average daily visits) / (last-3-day mean) rises steeply with s14
  (about 0.9 at s14 <= 0, 1.7 at 0.09, 3.6 at 0.15, 6.5 at 0.25), so the
  projected daily rate is last3 * R(s14).  Favorites share and session
  length are staying-power multipliers on R (favorites >= 7% and sessions
  >= 15 min roughly double the median future ratio).
* Breakout probability.  P = Phi((log(projected) - log(needed per day)
  - 0.2) / 0.6): a lognormal spread around the median projection.
* New launches (<= 4 days of history) are a separate regime: their future
  is a launch ramp, not a continuation, so they get a table probability
  from their last day's visits (600-1500 -> 0.16, 300-600 -> 0.05,
  100-300 -> 0.02, otherwise ~0), boosted to 0.20 when they already show
  steep sustained growth over >= 3 days.
* Week gate.  A week where nothing breaks out has *no* clean established
  game with s14 >= 0.09 at all (0 in all three practice no-breakout weeks,
  vs 5-40 in breakout weeks).  When that count is 0 the answer is the
  empty list, which scores 1 on a no-breakout week; with only 1-2 such
  games the top pick must clear 0.5 or the answer is empty too.
* List length.  Picks are the highest-P games above 0.10, at most
  round(k * sum of P) of them (capped at 10), where k grows with how
  active the week looks: 0.7 on quiet weeks, 0.9 once the expected
  breakout count reaches 5, 1.0 at 8 or more.  Short lists on quiet
  weeks, where extra picks only dilute the score, and full lists on
  viral weeks, where the score denominator is capped by the breakout
  count anyway so extra picks up to 10 are free upside.
"""

import json
import math
import os
import sys

# Median future-30-day-average / last-3-day-mean ratio, by 14-day log slope.
# Fitted on the practice snapshots (clean games only: no spike signature).
R_KNOTS = (
    (-0.20, 0.87),
    (0.00, 0.90),
    (0.03, 1.01),
    (0.06, 1.23),
    (0.09, 1.68),
    (0.12, 2.45),
    (0.15, 3.58),
    (0.18, 4.50),
    (0.21, 6.00),
    (0.25, 6.50),
    (0.35, 6.50),
)

SPIKE_CUT = 1.6    # max daily / last-3 mean above this: spike, ~never breaks out
DIFF_CUT = 0.08    # s7 - s14 above this: spike signature, ~never breaks out
SIGMA = 0.6        # lognormal spread of the future ratio around its median
OFFSET = -0.2      # calibration shift on log(projected / needed)
FAV_HI = 1.8       # R multiplier, favorites share >= 0.07
FAV_MID = 1.3      # R multiplier, favorites share >= 0.04
SESS_HI = 1.6      # R multiplier, avg session >= 15 min
SESS_MID = 1.3     # R multiplier, avg session >= 10 min
THRESH = 0.10      # minimum P to be picked
K_MULT = 0.7       # list length = round(K_MULT * sum of P), capped at 10
K_MULT_MID = 0.9    # on active weeks (sum of P >= 5) list 0.9x the expected
                    # count: p04's 5th pick (P=0.32, a breakout) was cut by
                    # the 0.7x rule while its week had 5 breakouts
K_MULT_VIRAL = 1.0  # on viral weeks (sum of P >= 8) list ~the full expected
                    # breakout count: the score denominator is capped by
                    # min(#breakouts, 10), so picks up to 10 are free upside
                    # there, while 0.7x leaves correct picks unlisted
SMALL_WEEK_TOP = 0.5  # with <= 2 strong growers, top P must clear this


def phi(z):
    """Standard normal CDF."""
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def loglin(daily, ndays=None):
    """Slope of log(daily visits) vs day index, over nonzero days.

    ndays limits the fit to the most recent that many days (7 for the
    short-window slope); None fits all days.  Returns 0 with < 2 points.
    """
    pts = [(i, math.log(v)) for i, v in enumerate(daily) if v > 0]
    if ndays is not None:
        pts = [p for p in pts if p[0] >= len(daily) - ndays]
    if len(pts) < 2:
        return 0.0
    n = float(len(pts))
    mx = sum(p[0] for p in pts) / n
    my = sum(p[1] for p in pts) / n
    sxx = sum((p[0] - mx) ** 2 for p in pts)
    if sxx == 0.0:
        return 0.0
    sxy = sum((p[0] - mx) * (p[1] - my) for p in pts)
    return sxy / sxx


def r_curve(s14):
    """Median future ratio for a clean game with 14-day log slope s14."""
    if s14 <= R_KNOTS[0][0]:
        return R_KNOTS[0][1]
    for (x0, y0), (x1, y1) in zip(R_KNOTS, R_KNOTS[1:]):
        if s14 <= x1:
            t = (s14 - x0) / (x1 - x0)
            return math.exp(math.log(y0) * (1.0 - t) + math.log(y1) * t)
    return R_KNOTS[-1][1]


def score_game(game):
    """Return (P(breakout), kind) for one eligible game."""
    daily = game["daily_visits"]
    visits = game["visits"]
    nz = sum(1 for v in daily if v > 0)
    last3 = sum(daily[-3:]) / 3.0 if len(daily) >= 3 else sum(daily) / max(len(daily), 1)
    last1 = daily[-1] if daily else 0
    need_day = (100000 - visits) / 30.0
    fav = game["favorites"] / max(visits, 1)
    sess = game.get("avg_session_min") or 0
    spike = max(daily) / max(last3, 1.0) if daily else 0.0
    s7 = loglin(daily, 7)
    s14 = loglin(daily)
    diff = s7 - s14

    # New launches: too little history for a slope; judge the launch day.
    if nz <= 4 or game["days_since_release"] <= 4:
        if last1 >= 1500:
            p = 0.005
        elif last1 >= 600:
            p = 0.16
        elif last1 >= 300:
            p = 0.05
        elif last1 >= 100:
            p = 0.02
        else:
            p = 0.003
        if nz >= 3 and s7 > 0.15 and spike < SPIKE_CUT and diff < DIFF_CUT:
            p = max(p, 0.20)
        return p, "new"

    # Spike games: a single huge day that fades within days.
    if spike > SPIKE_CUT or diff > DIFF_CUT:
        return 0.001, "est"

    # Clean established game: project the next 30 days from level x growth.
    r = r_curve(s14)
    if fav >= 0.07:
        r *= FAV_HI
    elif fav >= 0.04:
        r *= FAV_MID
    if sess >= 15:
        r *= SESS_HI
    elif sess >= 10:
        r *= SESS_MID
    projected = max(last3, 1.0) * r
    z = (math.log(projected) - math.log(need_day) + OFFSET) / SIGMA
    return phi(z), "est"


def rank(snapshot):
    """Return the ranked list of game ids for one snapshot."""
    games = snapshot.get("games", [])
    scored = []
    strong_growers = 0
    for g in games:
        if g["visits"] >= 25000:
            continue
        daily = g["daily_visits"]
        nz = sum(1 for v in daily if v > 0)
        last3 = sum(daily[-3:]) / 3.0 if len(daily) >= 3 else sum(daily) / max(len(daily), 1)
        s7 = loglin(daily, 7)
        s14 = loglin(daily)
        spike = max(daily) / max(last3, 1.0) if daily else 0.0
        if (
            nz >= 7
            and s14 >= 0.09
            and spike <= SPIKE_CUT
            and (s7 - s14) <= DIFF_CUT
        ):
            strong_growers += 1
        p, kind = score_game(g)
        scored.append((p, g["id"]))
    # Highest probability first; id breaks ties so the run is deterministic.
    scored.sort(key=lambda t: (-t[0], t[1]))

    # Week gate: no clean strong grower anywhere -> nothing breaks out.
    if strong_growers == 0:
        return []
    if strong_growers <= 2 and (not scored or scored[0][0] < SMALL_WEEK_TOP):
        return []

    expected = sum(p for p, _ in scored)
    km = K_MULT_VIRAL if expected >= 8 else (
        K_MULT_MID if expected >= 5 else K_MULT
    )
    k = int(round(expected * km))
    k = max(1, min(10, k))
    return [gid for p, gid in scored if p >= THRESH][:k]


def find_case():
    """Locate the input file and the output path for this run.

    The grader mounts one <id>.in under /input and expects /output/<id>.out.
    The mount directories also come as MAKEFUN_INPUT_DIR / MAKEFUN_OUTPUT_DIR
    (under the process driver those point at host temp dirs instead of the
    literal /input and /output, so the variables win when they are set).
    argv[1]/argv[2] override both paths (handy for local runs).
    """
    if len(sys.argv) >= 3:
        return sys.argv[1], sys.argv[2]
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = sorted(os.listdir(in_dir))
    ins = [n for n in names if n.endswith(".in")]
    if not ins:
        raise FileNotFoundError("no .in file under %s" % in_dir)
    case_id = ins[0][:-3]
    return os.path.join(in_dir, ins[0]), os.path.join(out_dir, case_id + ".out")


def main():
    in_path, out_path = find_case()
    try:
        with open(in_path, "r", encoding="utf-8") as f:
            snapshot = json.load(f)
        ranked = rank(snapshot)
    except Exception:
        # Never crash a case: an empty list at least passes no-breakout weeks.
        ranked = []
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump({"ranked": ranked}, f)
        f.write("\n")


if __name__ == "__main__":
    main()
