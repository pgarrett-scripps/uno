# First RT curve that follows the bend: the three variants (written before any of them ran)

Design and marks: agent-teams/projects/uno/notes/2026-12-28-rt-curve-fix.md. Start of every variant: `fit_ransac_seeded` at 2.5 min with 4000 lines and the rt seed, as today.

Common to all three
- Then 1.0, 0.5 and 0.3 min. At each: take the pairs within that distance of the current curve, fit the bent curve (`Calibration::fit`) on them, repeat until the pairs no longer change, at most 5 times.
  With under 50 pairs the curve so far is kept and the narrowing ends.
- After every fit (the start included) both ends continue with a slope: the median of all pairwise slopes of the outer quarter of the knots (at least 3 knots), not negative,
  and stop at the first and last observed RT of the run's features.

Variants
1. **all**: the pairs come from all anchors each time (the lead's design).
2. **last**: the pairs come from the last inliers only.
3. **support** (my choice): as `all`, but stretches of the curve without real support are left out of each fit, so that the end slope replaces them.
   The anchors are cut into 20 stretches of equal count by predicted RT. A stretch counts if it holds at least twice as many pairs within the distance d as chance gives,
   chance = a quarter of the pairs between d and 5 d from the curve (that ring is 4 times as wide), and at least 3 pairs.
   Reason: without narrowing A05, E04 seed 2, C02 and C04 are still 20-45 min off for the worst tenth. The start line runs on straight past the bend and collects random anchors there;
   `all` cannot drop them.

Choice (lead's rule): distance to the reference curve over the anchors, median and worst tenth, then coverage. Read as: per anchor set the median over 200 rt seeds; a variant is
better in a set if its worst tenth is lower; the variant that has the lowest worst tenth in most of the 21 sets is chosen, ties by the median distance, then by coverage.
Coverage = share of the anchors between the first and last fitted knot (without the added slopes).
Caution: the reference is the best stage of today's best search of the run. Where today works (200pg_rep1) it favours today's curve.
Also printed: today's curve, for comparison only.
