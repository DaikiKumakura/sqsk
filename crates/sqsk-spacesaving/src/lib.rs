//! SpaceSaving heavy-hitter sketch (Metwally, Agrawal and El Abbadi 2005)
//! with the exact behaviour of stream-lib's `StreamSummary` 2.9.8, so the
//! retained counters, their order, counts and errors are identical:
//! - counters live in buckets of equal count, ordered by count; within a
//!   bucket, counters are kept in the order they arrived there;
//! - a new item, when the sketch is full, takes over the counter that
//!   arrived first in the minimum bucket, with error = that minimum count;
//! - an incremented counter moves to the end of the bucket of its new count.
//!
//! Guarantees for an item with true count `f` and `N = total_weight`:
//! a retained counter gives `count - error <= f <= count`, and
//! `count - f <= N / capacity`; an absent item has `f <=` the minimum count
//! when the sketch is full, else `f = 0`.
//!
//! Merging (not part of stream-lib) follows parallel SpaceSaving (Cafaro,
//! Pulimeno and Tempesta 2016): an item missing from one side receives that
//! side's minimum count (0 if the side is not full) on both count and error;
//! the `capacity` largest counters are kept.

#![forbid(unsafe_code)]

use sqsk_types::{Mergeable, Sketch, SketchError};
use std::collections::{BTreeMap, HashMap};

/// Largest capacity.
pub const MAX_CAPACITY: u32 = 1 << 24;

const NIL: usize = usize::MAX;

#[derive(Debug, Clone)]
struct Node {
    item: u64,
    count: u64,
    error: u64,
    prev: usize,
    next: usize,
}

/// One retained counter.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Counter {
    /// Item (an SQSK element hash).
    pub item: u64,
    /// Upper bound on the item's count.
    pub count: u64,
    /// Maximum overestimation: the count is at least `count - error`.
    pub error: u64,
}

/// SpaceSaving sketch over 64-bit items.
#[derive(Debug, Clone)]
pub struct SpaceSaving {
    capacity: u32,
    total: u64,
    nodes: Vec<Node>,
    index: HashMap<u64, usize>,
    /// count -> (first arrived, last arrived)
    buckets: BTreeMap<u64, (usize, usize)>,
}

impl PartialEq for SpaceSaving {
    fn eq(&self, o: &Self) -> bool {
        self.capacity == o.capacity
            && self.total == o.total
            && self.internal_order() == o.internal_order()
    }
}

impl SpaceSaving {
    /// New empty sketch keeping at most `capacity` counters (1..=2^24).
    pub fn new(capacity: u32) -> Result<Self, SketchError> {
        if capacity == 0 || capacity > MAX_CAPACITY {
            return Err(SketchError::InvalidParameter(format!(
                "capacity = {capacity} outside 1..=2^24"
            )));
        }
        Ok(Self {
            capacity,
            total: 0,
            nodes: Vec::new(),
            index: HashMap::new(),
            buckets: BTreeMap::new(),
        })
    }

    /// Restore from counters in internal order (ascending count; within a
    /// count, arrival order), as written by [`SpaceSaving::internal_order`].
    pub fn from_parts(
        capacity: u32,
        total: u64,
        counters: &[Counter],
    ) -> Result<Self, SketchError> {
        let mut s = Self::new(capacity)?;
        if counters.len() > capacity as usize {
            return Err(SketchError::InvalidState(
                "more counters than capacity".into(),
            ));
        }
        let mut lower_sum = 0u64;
        let mut last = 0u64;
        for c in counters {
            if c.count == 0 || c.error > c.count || c.count < last {
                return Err(SketchError::InvalidState(
                    "SpaceSaving counters out of order or inconsistent".into(),
                ));
            }
            last = c.count;
            lower_sum = lower_sum
                .checked_add(c.count - c.error)
                .filter(|&v| v <= total)
                .ok_or_else(|| {
                    SketchError::InvalidState("guaranteed counts exceed total weight".into())
                })?;
            if s.index.contains_key(&c.item) {
                return Err(SketchError::InvalidState(
                    "duplicate SpaceSaving item".into(),
                ));
            }
            s.push(*c);
        }
        s.total = total;
        Ok(s)
    }

    fn push(&mut self, c: Counter) {
        let i = self.nodes.len();
        self.nodes.push(Node {
            item: c.item,
            count: c.count,
            error: c.error,
            prev: NIL,
            next: NIL,
        });
        self.index.insert(c.item, i);
        self.attach(i);
    }

    /// Append node `i` at the end of the bucket of its count.
    fn attach(&mut self, i: usize) {
        let count = self.nodes[i].count;
        self.nodes[i].next = NIL;
        match self.buckets.get_mut(&count) {
            Some((_, last)) => {
                let l = *last;
                *last = i;
                self.nodes[i].prev = l;
                self.nodes[l].next = i;
            }
            None => {
                self.nodes[i].prev = NIL;
                self.buckets.insert(count, (i, i));
            }
        }
    }

    fn detach(&mut self, i: usize) {
        let (count, prev, next) = (self.nodes[i].count, self.nodes[i].prev, self.nodes[i].next);
        if prev != NIL {
            self.nodes[prev].next = next;
        }
        if next != NIL {
            self.nodes[next].prev = prev;
        }
        let b = self
            .buckets
            .get_mut(&count)
            .expect("bucket of a live counter");
        if prev == NIL && next == NIL {
            self.buckets.remove(&count);
        } else {
            if b.0 == i {
                b.0 = next;
            }
            if b.1 == i {
                b.1 = prev;
            }
        }
    }

    /// Add `weight` occurrences of `item` (`weight = 0` does nothing).
    pub fn update(&mut self, item: u64, weight: u64) {
        if weight == 0 {
            return;
        }
        self.total = self.total.saturating_add(weight);
        let i = match self.index.get(&item) {
            Some(&i) => i,
            None if self.nodes.len() < self.capacity as usize => {
                self.push(Counter {
                    item,
                    count: 0,
                    error: 0,
                });
                self.nodes.len() - 1
            }
            None => {
                let (&min, &(first, _)) = self
                    .buckets
                    .iter()
                    .next()
                    .expect("full sketch has counters");
                self.index.remove(&self.nodes[first].item);
                self.index.insert(item, first);
                self.nodes[first].item = item;
                self.nodes[first].error = min;
                first
            }
        };
        self.detach(i);
        self.nodes[i].count = self.nodes[i].count.saturating_add(weight);
        self.attach(i);
    }

    /// Capacity.
    pub fn capacity(&self) -> u32 {
        self.capacity
    }

    /// Total inserted weight.
    pub fn total_weight(&self) -> u64 {
        self.total
    }

    /// Number of retained counters.
    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    /// Whether no counter is retained.
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    /// Upper bound on the count of any item not retained: the minimum count
    /// when full, else 0.
    pub fn absent_upper_bound(&self) -> u64 {
        if self.nodes.len() < self.capacity as usize {
            0
        } else {
            self.buckets.keys().next().copied().unwrap_or(0)
        }
    }

    /// Guaranteed bounds `(lower, upper)` on the count of `item`.
    pub fn bounds(&self, item: u64) -> (u64, u64) {
        match self.index.get(&item) {
            Some(&i) => (
                self.nodes[i].count - self.nodes[i].error,
                self.nodes[i].count,
            ),
            None => (0, self.absent_upper_bound()),
        }
    }

    fn bucket_counters(&self, first: usize) -> impl Iterator<Item = Counter> + '_ {
        std::iter::successors(Some(first), |&i| {
            Some(self.nodes[i].next).filter(|&n| n != NIL)
        })
        .map(|i| {
            let n = &self.nodes[i];
            Counter {
                item: n.item,
                count: n.count,
                error: n.error,
            }
        })
    }

    /// Counters from the largest count down; within a count, arrival order
    /// (stream-lib `topK`).
    pub fn top(&self) -> Vec<Counter> {
        self.buckets
            .values()
            .rev()
            .flat_map(|&(f, _)| self.bucket_counters(f))
            .collect()
    }

    /// Counters in internal order: ascending count; within a count, arrival
    /// order. [`SpaceSaving::from_parts`] restores the exact state from it.
    pub fn internal_order(&self) -> Vec<Counter> {
        self.buckets
            .values()
            .flat_map(|&(f, _)| self.bucket_counters(f))
            .collect()
    }
}

impl Sketch for SpaceSaving {
    fn algorithm(&self) -> &'static str {
        "space-saving"
    }
}

impl Mergeable for SpaceSaving {
    /// Parallel SpaceSaving merge; requires equal capacity. The result keeps
    /// the `capacity` largest counts (ties: smaller item first) and is laid
    /// out in ascending count, ties by ascending item.
    fn merge(&mut self, o: &Self) -> Result<(), SketchError> {
        if self.capacity != o.capacity {
            return Err(SketchError::Incompatible(
                "SpaceSaving capacities differ".into(),
            ));
        }
        let (ma, mb) = (self.absent_upper_bound(), o.absent_upper_bound());
        let mut all: HashMap<u64, (u64, u64)> = HashMap::new();
        for c in self.internal_order() {
            all.insert(
                c.item,
                (c.count.saturating_add(mb), c.error.saturating_add(mb)),
            );
        }
        for c in o.internal_order() {
            all.entry(c.item)
                .and_modify(|e| {
                    *e = (
                        (e.0 - mb).saturating_add(c.count),
                        (e.1 - mb).saturating_add(c.error),
                    )
                })
                .or_insert((c.count.saturating_add(ma), c.error.saturating_add(ma)));
        }
        let mut v: Vec<Counter> = all
            .into_iter()
            .map(|(item, (count, error))| Counter { item, count, error })
            .collect();
        v.sort_by(|a, b| b.count.cmp(&a.count).then(a.item.cmp(&b.item)));
        v.truncate(self.capacity as usize);
        v.sort_by(|a, b| a.count.cmp(&b.count).then(a.item.cmp(&b.item)));
        let total = self.total.saturating_add(o.total);
        let mut r = Self::new(self.capacity)?;
        for c in v {
            r.push(c);
        }
        r.total = total;
        *self = r;
        Ok(())
    }
}
