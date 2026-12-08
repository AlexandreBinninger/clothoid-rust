//! Immutable axis-aligned bounding-box (AABB) hierarchy.
//!
//! The spatial indexing work of the original Clothoids project is
//! described by Enrico Bertolazzi, Paolo Bevilacqua and Marco Frego,
//! *Efficient intersection between splines of clothoids* (2020),
//! <https://doi.org/10.1016/j.matcom.2019.10.001>.
//! This Rust adaptation uses a balanced, flat median-split hierarchy.

use crate::{BoundingBox, Error, Point};
use std::{cmp::Ordering, collections::BinaryHeap, fmt};

const LEAF_CAPACITY: usize = 4;

#[derive(Debug, Clone, Copy)]
struct Entry {
    bounds: BoundingBox,
    original: usize,
}

#[derive(Debug, Clone, Copy)]
enum Kind {
    Leaf { start: usize, end: usize },
    Branch { left: usize, right: usize },
}

#[derive(Debug, Clone, Copy)]
struct Node {
    bounds: BoundingBox,
    count: usize,
    kind: Kind,
}

/// A reusable, immutable spatial index over axis-aligned bounding boxes.
///
/// Input indices are retained even though the boxes are spatially
/// reordered internally. A balanced median split along the largest
/// centroid spread creates a flat binary tree of small leaves.
/// Empty input is supported. The index is safe to share across threads.
#[derive(Clone)]
pub struct AabbTree {
    entries: Vec<Entry>,
    nodes: Vec<Node>,
    root: Option<usize>,
    height: usize,
}

impl fmt::Debug for AabbTree {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("AabbTree")
            .field("boxes", &self.len())
            .field("nodes", &self.node_count())
            .field("height", &self.height())
            .field("bounds", &self.bounding_box())
            .finish()
    }
}

impl AabbTree {
    /// Build a spatial index over valid boxes, retaining their input order
    /// as item indices. The boxes themselves are not modified.
    pub fn from_boxes(boxes: &[BoundingBox]) -> Self {
        let mut entries: Vec<_> = boxes
            .iter()
            .enumerate()
            .map(|(original, &bounds)| Entry { bounds, original })
            .collect();
        let mut nodes = Vec::new();
        let (root, height) = if entries.is_empty() {
            (None, 0)
        } else {
            let (index, height) = build(&mut entries, 0, &mut nodes);
            (Some(index), height)
        };
        Self {
            entries,
            nodes,
            root,
            height,
        }
    }

    /// Number of original boxes.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Number of internal and leaf nodes.
    pub fn node_count(&self) -> usize {
        self.nodes.len()
    }

    /// Number of levels from root to deepest leaf (zero for an empty tree).
    pub fn height(&self) -> usize {
        self.height
    }

    /// Union of all indexed boxes, cached at the root.
    pub fn bounding_box(&self) -> Option<BoundingBox> {
        self.root.map(|root| self.nodes[root].bounds)
    }

    /// Find all boxes intersecting the query box, including boundary contact.
    /// Returned original indices are sorted in ascending order.
    pub fn query(&self, bounds: &BoundingBox) -> Vec<usize> {
        self.query_with_margin(bounds, 0.0)
            .expect("zero margin is valid")
    }

    /// Expand the query by a finite nonnegative margin before searching.
    pub fn query_with_margin(
        &self,
        bounds: &BoundingBox,
        margin: f64,
    ) -> Result<Vec<usize>, Error> {
        validate_margin(margin)?;
        let query = expanded(bounds, margin);
        let Some(root) = self.root else {
            return Ok(Vec::new());
        };
        let mut stack = vec![root];
        let mut indices = Vec::new();
        while let Some(i) = stack.pop() {
            let node = &self.nodes[i];
            if !query.intersects(&node.bounds) {
                continue;
            }
            match node.kind {
                Kind::Leaf { start, end } => {
                    for entry in &self.entries[start..end] {
                        if query.intersects(&entry.bounds) {
                            indices.push(entry.original);
                        }
                    }
                }
                Kind::Branch { left, right } => {
                    stack.push(right);
                    stack.push(left);
                }
            }
        }
        indices.sort_unstable();
        Ok(indices)
    }

    /// Find the nearest *bounding box* to a finite point, not the nearest
    /// underlying geometry. Ties select the smallest original index.
    pub fn nearest_box(&self, point: Point) -> Result<Option<(usize, f64)>, Error> {
        if !point.is_finite() {
            return Err(Error::NonFiniteInput);
        }
        let mut best: Option<(usize, f64)> = None;
        self.visit_nearest(point, |index, lower| {
            if best.is_none_or(|(i, d)| lower < d || (lower == d && index < i)) {
                best = Some((index, lower));
            }
            Ok(best.map_or(f64::INFINITY, |(_, d)| d))
        })?;
        if best.is_some_and(|(_, d)| !d.is_finite()) {
            return Err(Error::NumericalRange);
        }
        Ok(best)
    }

    /// Return all intersecting ordered pairs of original indices in this
    /// tree and the other tree. The margin expands the first box.
    /// Results are sorted lexicographically; querying a tree against itself
    /// includes diagonal pairs and both orientations.
    pub fn overlapping_pairs(
        &self,
        other: &Self,
        margin: f64,
    ) -> Result<Vec<(usize, usize)>, Error> {
        validate_margin(margin)?;
        let mut pairs = Vec::new();
        self.visit_overlaps(other, margin, |i, j| {
            pairs.push((i, j));
            Ok(())
        })?;
        pairs.sort_unstable();
        Ok(pairs)
    }

    /// Best-first branch-and-bound traversal. The visitor returns an
    /// upper bound on the actual distance, which can be much tighter than
    /// the box distance. Equal lower bounds are retained for deterministic
    /// tie handling in the narrow phase.
    pub(crate) fn visit_nearest(
        &self,
        point: Point,
        mut visit: impl FnMut(usize, f64) -> Result<f64, Error>,
    ) -> Result<(), Error> {
        let Some(root) = self.root else {
            return Ok(());
        };
        let mut queue = BinaryHeap::new();
        queue.push(QueueItem {
            lower: self.nodes[root].bounds.distance_lower(point),
            kind: QueueKind::Node(root),
        });
        let mut upper = f64::INFINITY;
        while let Some(item) = queue.pop() {
            if item.lower > upper {
                break;
            }
            match item.kind {
                QueueKind::Node(index) => match self.nodes[index].kind {
                    Kind::Leaf { start, end } => {
                        for entry in &self.entries[start..end] {
                            let lower = entry.bounds.distance_lower(point);
                            if lower <= upper {
                                queue.push(QueueItem {
                                    lower,
                                    kind: QueueKind::Entry(entry.original),
                                });
                            }
                        }
                    }
                    Kind::Branch { left, right } => {
                        for child in [left, right] {
                            let lower = self.nodes[child].bounds.distance_lower(point);
                            if lower <= upper {
                                queue.push(QueueItem {
                                    lower,
                                    kind: QueueKind::Node(child),
                                });
                            }
                        }
                    }
                },
                QueueKind::Entry(original) => {
                    upper = upper.min(visit(original, item.lower)?);
                }
            }
        }
        Ok(())
    }

    /// Dual-tree broad-phase traversal. Stream candidate leaf pairs
    /// directly to the narrow phase instead of allocating a quadratic
    /// candidate list. Each leaf pair is visited at most once.
    pub(crate) fn visit_overlaps(
        &self,
        other: &Self,
        margin: f64,
        mut visit: impl FnMut(usize, usize) -> Result<(), Error>,
    ) -> Result<(), Error> {
        self.visit_overlaps_until(other, margin, |i, j| {
            visit(i, j)?;
            Ok(false)
        })?;
        Ok(())
    }

    /// Stop traversal immediately when a candidate visitor confirms a hit.
    pub(crate) fn visit_overlaps_until(
        &self,
        other: &Self,
        margin: f64,
        mut visit: impl FnMut(usize, usize) -> Result<bool, Error>,
    ) -> Result<bool, Error> {
        let (Some(a), Some(b)) = (self.root, other.root) else {
            return Ok(false);
        };
        let mut stack = vec![(a, b)];
        while let Some((ai, bi)) = stack.pop() {
            let a = &self.nodes[ai];
            let b = &other.nodes[bi];
            if !expanded(&a.bounds, margin).intersects(&b.bounds) {
                continue;
            }
            match (a.kind, b.kind) {
                (Kind::Leaf { start: sa, end: ea }, Kind::Leaf { start: sb, end: eb }) => {
                    for left in &self.entries[sa..ea] {
                        let bounds = expanded(&left.bounds, margin);
                        for right in &other.entries[sb..eb] {
                            if bounds.intersects(&right.bounds)
                                && visit(left.original, right.original)?
                            {
                                return Ok(true);
                            }
                        }
                    }
                }
                (Kind::Branch { left, right }, Kind::Leaf { .. }) => {
                    stack.extend([(right, bi), (left, bi)]);
                }
                (Kind::Leaf { .. }, Kind::Branch { left, right }) => {
                    stack.extend([(ai, right), (ai, left)]);
                }
                (
                    Kind::Branch {
                        left: al,
                        right: ar,
                    },
                    Kind::Branch {
                        left: bl,
                        right: br,
                    },
                ) => {
                    // Refining the larger subtree first tends to keep the
                    // overlap rectangles small; use spatial extent as a tie.
                    if a.count > b.count
                        || (a.count == b.count && extent(&a.bounds) >= extent(&b.bounds))
                    {
                        stack.extend([(ar, bi), (al, bi)]);
                    } else {
                        stack.extend([(ai, br), (ai, bl)]);
                    }
                }
            }
        }
        Ok(false)
    }
}

fn validate_margin(margin: f64) -> Result<(), Error> {
    if !margin.is_finite() {
        return Err(Error::NonFiniteInput);
    }
    if margin < 0.0 {
        return Err(Error::InvalidBounds);
    }
    Ok(())
}

fn expanded(bounds: &BoundingBox, margin: f64) -> BoundingBox {
    if margin == 0.0 {
        *bounds
    } else {
        bounds.padded(margin)
    }
}

fn extent(bounds: &BoundingBox) -> f64 {
    bounds.width().max(bounds.height())
}

fn center(bounds: &BoundingBox, axis: usize) -> f64 {
    let a = bounds.min();
    let b = bounds.max();
    if axis == 0 {
        0.5 * a.x + 0.5 * b.x
    } else {
        0.5 * a.y + 0.5 * b.y
    }
}

fn build(entries: &mut [Entry], start: usize, nodes: &mut Vec<Node>) -> (usize, usize) {
    let count = entries.len();
    let mut bounds = entries[0].bounds;
    let mut min = [f64::INFINITY; 2];
    let mut max = [f64::NEG_INFINITY; 2];
    for entry in entries.iter() {
        bounds = bounds.union(&entry.bounds);
        for axis in 0..2 {
            let c = center(&entry.bounds, axis);
            min[axis] = min[axis].min(c);
            max[axis] = max[axis].max(c);
        }
    }
    let index = nodes.len();
    // Reserve a node before recursively appending its children.
    nodes.push(Node {
        bounds,
        count,
        kind: Kind::Leaf {
            start,
            end: start + count,
        },
    });
    if count <= LEAF_CAPACITY {
        return (index, 1);
    }
    let axis = usize::from(max[1] - min[1] > max[0] - min[0]);
    let middle = count / 2;
    entries.select_nth_unstable_by(middle, |a, b| {
        center(&a.bounds, axis)
            .total_cmp(&center(&b.bounds, axis))
            .then_with(|| a.original.cmp(&b.original))
    });
    let (left, right) = entries.split_at_mut(middle);
    let (li, lh) = build(left, start, nodes);
    let (ri, rh) = build(right, start + middle, nodes);
    nodes[index].kind = Kind::Branch {
        left: li,
        right: ri,
    };
    (index, 1 + lh.max(rh))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum QueueKind {
    Entry(usize),
    Node(usize),
}

#[derive(Debug, Clone, Copy)]
struct QueueItem {
    lower: f64,
    kind: QueueKind,
}

impl PartialEq for QueueItem {
    fn eq(&self, other: &Self) -> bool {
        self.lower.total_cmp(&other.lower) == Ordering::Equal && self.kind == other.kind
    }
}
impl Eq for QueueItem {}
impl Ord for QueueItem {
    fn cmp(&self, other: &Self) -> Ordering {
        // BinaryHeap is a max heap; reverse the comparison for best-first
        // traversal and deterministic ordering of equal bounds.
        other
            .lower
            .total_cmp(&self.lower)
            .then_with(|| other.kind.cmp(&self.kind))
    }
}
impl PartialOrd for QueueItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
