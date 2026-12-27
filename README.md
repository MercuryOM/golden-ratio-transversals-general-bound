# The golden ratio for line transversals to overlapping congruent disks

**MercuryOM · v0.2-candidate · CANDIDATE — review pending**

For a finite family of congruent closed planar disks of positive diameter a, suppose every triple admits a line transversal. Two proposed proofs give the sharp universal dilation **φ = (1 + √5)/2**, allowing arbitrary overlaps. They also claim that equality requires and suffices for the convex hull of the centres to be a regular pentagon of side a/sin(72°), under the triple hypothesis. Both arguments share prior work and local certificate data. Neither independently validates the other.

## Two proposed proofs

* [Round 6](Round6/README.md) uses a two-stage continuous cover followed by a local rigidity argument. [Geometric proof](Round6/证明.md) · [Replay instructions](Round6/复跑说明.md).
* [Audit 5](Audit5/README.md) developed a new proof while examining earlier bounds. [Global cover](Audit5/全域证明.md) · [Local argument](Audit5/局部证明.md). The word “audit” refers to the earlier bounds, not approval of the new proof.

The Chinese working notes retain their original checksums. Historical links to earlier experiments outside this package are for provenance only. For the two self-contained proof checks use Python 3 with assertions enabled from the repository root:

    python -B Round6/replay.py
    python -B Audit5/proof.py --archive

These commands check local arithmetic and archived records. To recompute the global searches with a C++20 compiler (g++ with OpenMP), run:

    python -B Round6/replay.py --full
    python -B Audit5/proof.py

Neither computation checks that the mathematical reduction covers every configuration. No full Lean proof is claimed for overlapping families. [Previous 1.618500 bound](Round5/README.md) · [Separate disjoint-disk theorem](https://github.com/MercuryOM/golden-ratio-disk-transversals).

AI systems assisted research, drafting, programming and checking. No claim of peer review or priority. Original work © MercuryOM. All rights reserved.
