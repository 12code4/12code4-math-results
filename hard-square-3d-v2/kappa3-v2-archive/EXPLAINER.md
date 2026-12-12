# Counting "no two neighbours" patterns in 3D — plain-language explainer

**The question.** Take a big cube of the 3D grid. Colour some points, with one rule: no two
coloured points may be next to each other. How many patterns are there? For n points the count
grows like κ₃ⁿ, and κ₃ is the number we want. In 2D the analogue (≈ 1.50305) is known to many
digits. In 3D the best proven range (2010) was 1.43659 ≤ κ₃ ≤ 1.43782; the true value is believed
to be about 1.43659.

**How upper bounds work.** Wrap the grid into a tube: periodic in two directions, infinite in the
third. A tube's growth rate can be computed exactly by a "transfer matrix": list every allowed
pattern on one slice, and record which slices may sit next to each other. A neat inequality says
the tube's rate is never below κ₃, so every tube gives an upper bound, and fatter tubes give better
ones. The catch: the number of slice patterns explodes. The 2010 record used slices of 6 × 8
points with 318 million patterns and 21,700 CPU-hours.

**Our twist.** We cut the slices diagonally (planes x − y = constant) instead of along the axes.
In a diagonal slice the points split into separate lines that do not touch each other, so a slice
pattern is just a choice of pattern on each line. That makes slices much cheaper: for the same
tube thickness there are far fewer patterns to track. A tube whose cross-section covers about
the same area as the 2010 one needs only 34 million patterns, and its bound already comes out
lower: below 1.4377387 against 1.4378163. A slightly larger tube (230 million patterns, about half an
hour of cloud time) brings it down to 1.4374413.

**Why we trust it.** The inequality is proved in three short steps (notes/diagonal-tube-proof.md).
The number comes from a computer, so the final check is done with every addition rounded upward;
that gives a guaranteed upper bound, not an estimate. A second, independently written program
rechecks it, and a third one redoes the smaller certificate in exact whole-number arithmetic.

**Words to know.** *Independent set*: a set of points with no two neighbours. *Transfer matrix*:
a table saying which slice patterns can follow which. *Perron eigenvalue*: the growth factor of
that table. *Collatz–Wielandt bound*: a way to turn any positive trial vector into a guaranteed
upper bound on that growth factor.
