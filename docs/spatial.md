# AABB spatial hierarchy

This chapter describes the segment-level spatial acceleration in the
native Rust **port of [Clothoids](https://github.com/ebertolazzi/Clothoids)**
by Enrico Bertolazzi and Marco Frego. The original project and
Bertolazzi, Paolo Bevilacqua and Frego's research on intersection
algorithms are the scientific foundation of the port.

## Using the index

Each validated `CompositeCurve` has an AABB (axis-aligned bounding box)
hierarchy over its component clothoids. It is constructed lazily on
the first request for bounds, projection, intersections or explicit
spatial indexing, and reused thereafter.

```rust
use clothoid::{BoundingBox, ClothoidSpline, Point};

let points = [
    Point::new(0., 0.),
    Point::new(1., 0.5),
    Point::new(2., 0.8),
    Point::new(3., 0.2),
];
let spline = ClothoidSpline::interpolate(&points).unwrap();
let curve = spline.as_composite();

let index = curve.spatial_index().unwrap();
let region = BoundingBox::new(
    Point::new(0.5, 0.0),
    Point::new(1.5, 1.0),
).unwrap();

let candidates = index.query(&region);
let nearest = curve.project(Point::new(1.2, 1.5)).unwrap();
```

The candidate indices are original segment indices. A box overlap
does not imply an actual curve intersection: it is a conservative
broad phase. The `project` and `intersections` methods automatically
use the hierarchy, so existing callers do not need to change their code.

You can also build an independent index over your own finite boxes:

```rust
use clothoid::{AabbTree, BoundingBox, Point};

let boxes = [
    BoundingBox::new(Point::new(0., 0.), Point::new(1., 1.)).unwrap(),
    BoundingBox::new(Point::new(2., 2.), Point::new(3., 3.)).unwrap(),
];
let tree = AabbTree::from_boxes(&boxes);
let closest_box = tree.nearest_box(Point::new(0.5, 0.5)).unwrap();
assert_eq!(closest_box, Some((0, 0.0)));
```

The public index supports:

- `len`, `is_empty`, `node_count`, `height` and `bounding_box`;
- inclusive box queries, with optional nonnegative margin;
- nearest **box** selection (not the nearest point of the enclosed geometry);
- overlapping ordered pairs between two trees.

Public box-query outputs are sorted by original index, and pair outputs
are sorted lexicographically. Empty trees and degenerate point boxes
are supported.

Run the complete example with:

```sh
cargo run --example spatial_queries
```

## Construction and cache

![A small clothoid spline grouped into bounding-box leaves, alongside a schematic tree with branches pruned for a query region](assets/aabb-hierarchy.svg)

*Only overlapping branches need to be explored. The diagram uses
16 spatially ordered segments and the same four-item leaf capacity
as the implementation.*

Each leaf retains at most four original segment bounding boxes.
Internal nodes contain the union of their descendants. Construction
splits the boxes at the median centroid along the axis with the
largest centroid spread. If centroids coincide, the original index
breaks ties, so the tree stays balanced even for coincident boxes.

The flat node array is immutable after construction. Construction
requires $\mathcal{O}(n\log n)$ work and $\mathcal{O}(n)$ storage;
height is $\mathcal{O}(\log n)$.
The segment boxes are calculated using the geometric bounds
described in [geometry.md](geometry.md), including their numerical
rounding allowances.

The composite curve caches its index in a thread-safe lazy initializer.
Construction of a spline alone does not compute its spatial hierarchy.
Clones of a composite share the same immutable cache. A successful append detaches the cache from existing clones. Geometric
equality is independent of the cache state. Transforming, reversing
or trimming creates a new composite, so it cannot reuse stale bounds.

## Projection and intersection traversal

### Point projection

A priority queue explores nodes and individual boxes in increasing
distance-lower-bound order. For an AABB $B$ enclosing a curve
segment $C$, the query point $\mathbf q$ has a distance bound

$$
d(\mathbf q,B)\le d(\mathbf q,C).
$$

A segment projection supplies a valid upper bound $d_{\mathrm{best}}$
on the minimum distance. Once the next box satisfies
$d(\mathbf q,B)>d_{\mathrm{best}}$, remaining nodes cannot improve
the result.

At equal distances, the earlier global arc-length parameter wins.
The narrow-phase projection uses the specialized point-clothoid
algorithm described in [geometry.md](geometry.md).

### Curve intersection

A dual-tree traversal begins at the two roots. Disjoint node pairs
are discarded; overlapping branches are refined until both sides
are leaves. Only overlapping leaf boxes reach the existing isolated
curve intersection solver. Candidate pairs are streamed directly
to the narrow phase, instead of accumulating an all-pairs list.
For two general clothoids, the narrow phase also builds a subarc-level
tree over tangent triangles with a ten-degree heading limit, following
the original Clothoids intersection algorithm.

A conservative global rounding allowance is included in the
broad-phase margin. This is at least as large as the segment-level
floating-point allowance, so the hierarchy does not remove viable
narrow-phase contacts because of different numerical tolerances.
Global parameters and join deduplication remain unchanged.

The tree makes ordinary spatially localized projection and intersection
queries much cheaper. Worst-case work can still be $\mathcal{O}(n)$
for projection or $\mathcal{O}(nm)$ for trees whose boxes all overlap;
the hierarchy does not claim uniformly sublinear behavior. This is a
segment-level cached index. The subarc triangle indices used for
individual intersections are built per query, not cached. Regular
offset projection and intersections use the same subarc triangles;
composite offsets also use a segment AABB tree, rebuilt per query.

## Benchmarks

```sh
cargo bench --bench spatial
```

The dependency-free benchmark creates an actual G² clothoid spline
through sinusoidal waypoints and a transverse segmented line. It
compares against a **cached-box linear broad phase**, with the same
underlying segment projection and intersection routines. Both
benchmarked query paths use the explicit tolerance APIs and reuse their boxes; the first AABB index
construction is timed separately.

Release-candidate local optimized-build measurements (median of five batches):

| Segments per curve | Operation | Cached linear scan | AABB tree | Speedup |
| ---: | --- | ---: | ---: | ---: |
| 1,024 | Projection | 3.94 ms | 43.78 µs | 90× |
| 1,024 | Intersections | 1.80 ms | 9.81 µs | 183× |
| 4,096 | Projection | 17.12 ms | 52.54 µs | 326× |
| 4,096 | Intersections | 29.38 ms | 17.75 µs | 1,656× |

| Segments | AABB nodes | Levels | First index construction | Retained intersection candidates |
| ---: | ---: | ---: | ---: | ---: |
| 1,024 | 511 | 9 | 0.65 ms | 1 / 1,048,576 |
| 4,096 | 2,047 | 11 | 2.36 ms | 2 / 16,777,216 |

These are representative local measurements, not performance
guarantees or a direct comparison with the C++ upstream AABB code.
The speedup depends on spatial distribution, query location and
overlap density. The test suite also checks randomized box queries,
nearest-box selection, dual-tree pairs, concurrent cache use,
projection and actual spline intersections against brute-force
references.

## Please cite the original authors

If you use spatial queries in this Rust port, please cite the
original research by **Enrico Bertolazzi, Paolo Bevilacqua and
Marco Frego**, [Efficient intersection between splines of
clothoids](https://doi.org/10.1016/j.matcom.2019.10.001) (2020),
and **Marco Frego and Enrico Bertolazzi**,
[Point-Clothoid Distance and Projection Computation](https://doi.org/10.1137/18M1200439)
(2019). See the [complete credits and papers](credits.md) and
[BibTeX bibliography](../CITATION.bib).
