# Referee report: (3,4,6,4) bond, 0.5044672 ≤ p_c ≤ 0.5418416
Fresh, blind AI referee (Claude subagent, 2026-12-07; AI check, not human). It rebuilt the
lattice and all exact computations from scratch before reading the author's code. Its harness
could not write the report file, so this is its report as handed back, transcribed by the author
session without changing findings. Its code and logs are in this folder.

## Verdict: HOLDS (conditional on Bollobás–Riordan Cor. 2.3). No mathematical fixes needed.

## 1. Mathematics
- Lattice [verified, finite window, geometric build from unit hexagons]: 726 interior vertices, all
  degree 4 with face cycle (3,4,6,4); squares have the stated corners and edges, no diagonals.
- Unit decomposition [verified]: 12 edges and 9 vertices per unit, every interior edge in exactly
  one unit, A-corners in 2 units, B-corners internal. R3 tiles the units [proved]: index-3
  sublattice, the 3 corners in distinct cosets; 3 internal A-corners, 12 on the boundary.
- Transfer to the infinite lattices [proved, elementary]: regions share only boundary vertices, so
  boundary partitions are independent in both models; the reference generators are i.i.d. because
  the lexicographic side orientation is translation invariant; an infinite cluster exists iff the
  joined boundary partitions have an infinite class. Lattice ≤_st subcritical reference (exponential
  decay) gives p_c ≥ p; lattice ≥_st supercritical reference gives p_c ≤ p. Restricting to NC(n)
  loses nothing: every realised partition is non-crossing in the boundary order, and a flow along
  merge arcs is an explicit monotone coupling.
- BR Cor. 2.3 [literature, read first-hand from arXiv:1001.4674]: needs a labelled 3-uniform
  hyperlattice isomorphic to its labelled dual with opposite labels; no symmetry of the law is
  required, so q_1 ≠ q_2 is fine. The rotation through π maps U(v) labelled (A,B,C) onto the dual
  hyperedge of U(−v) with the same labels [proved], as in Entry 53. crit is exactly nonzero on both sides.

## 2. Independent exact computation
- crit [verified, exact]: −1.688426e−13 (lower), +4.941187e−13 (upper).
- Region laws [verified]: unit gluing and a separate frontier DP over the whole region agree exactly;
  154,600 lattice and 28,657 reference partitions realised.
- Stochastic order [verified, all up-sets of the 208,012 partitions of NC(12)]: exact weights
  rounded down at 2^100, int128 max-flow, exact flow re-check.
  - lower p = 0.5044672: verified; control 0.5044673 fails (witness up-set, exact weight −6.47e−8).
  - upper p = 0.5418416: verified; control 0.5418415 fails (witness up-set, exact weight −2.47e−7).

## 3. Comparison with the author's code (after its verdict)
No discrepancy: the .in unit laws equal its exact laws to 7e−40 relative; crit, realised counts and
side orientation match. Caveat: the author's two programs share the region and unit-law code
(l3464.py), so they are independent only from the gluing on; this referee removes that dependence.

## 4. Literature
Parviainen 2007: estimate 0.52483258, no rigorous bounds. Riordan–Walters 2007: [0.5246, 0.5251] at
99.9999% confidence (not a proof); they say many Parviainen–Wierman intervals are 0.1–0.2 wide.
Could not read: Parviainen–Wierman 2005 table, Parviainen's thesis, Wierman's ordering paper.
No published rigorous bond bound for (3,4,6,4) found in a brief search. **No novelty claim is supported.**

## Editorial
Folder name deg5_2026_12 was misleading ((3,4,6,4) has degree 4): renamed archimedean_bond_2026_12.
STATUS.md and the JOURNAL did not yet record the result (done in Entries 54–55).
