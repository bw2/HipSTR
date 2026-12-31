//! The sort and heap algorithms of GCC's C++ standard library.
//!
//! `std::sort` and the heap functions leave the order of equal elements unspecified, and HipSTR's output depends on that
//! order in a few places. These functions make the same comparisons and moves as GCC's, so ties end up in the same order.

/// Slices up to this length are sorted by insertion.
const THRESHOLD: usize = 16;

/// `std::sort`
pub fn sort<T>(items: &mut [T], mut less: impl FnMut(&T, &T) -> bool) {
    if items.is_empty() {
        return;
    }
    introsort_loop(items, 2 * items.len().ilog2(), &mut less);
    if items.len() > THRESHOLD {
        insertion_sort(&mut items[..THRESHOLD], &mut less);
        for i in THRESHOLD..items.len() {
            unguarded_linear_insert(items, i, &mut less);
        }
    } else {
        insertion_sort(items, &mut less);
    }
}

fn introsort_loop<T>(items: &mut [T], mut depth_limit: u32, less: &mut impl FnMut(&T, &T) -> bool) {
    let mut last = items.len();
    while last > THRESHOLD {
        if depth_limit == 0 {
            heap_sort(&mut items[..last], less);
            return;
        }
        depth_limit -= 1;
        let cut = partition_around_pivot(&mut items[..last], less);
        introsort_loop(&mut items[cut..last], depth_limit, less);
        last = cut;
    }
}

fn partition_around_pivot<T>(items: &mut [T], less: &mut impl FnMut(&T, &T) -> bool) -> usize {
    // Move the median of three elements to the front, where it serves as the pivot
    let (a, b, c) = (1, items.len() / 2, items.len() - 1);
    let median = if less(&items[a], &items[b]) {
        if less(&items[b], &items[c]) {
            b
        } else if less(&items[a], &items[c]) {
            c
        } else {
            a
        }
    } else if less(&items[a], &items[c]) {
        a
    } else if less(&items[b], &items[c]) {
        c
    } else {
        b
    };
    items.swap(0, median);

    let (mut first, mut last) = (1, items.len());
    loop {
        while less(&items[first], &items[0]) {
            first += 1;
        }
        last -= 1;
        while less(&items[0], &items[last]) {
            last -= 1;
        }
        if first >= last {
            return first;
        }
        items.swap(first, last);
        first += 1;
    }
}

fn insertion_sort<T>(items: &mut [T], less: &mut impl FnMut(&T, &T) -> bool) {
    for i in 1..items.len() {
        if less(&items[i], &items[0]) {
            items[..=i].rotate_right(1);
        } else {
            unguarded_linear_insert(items, i, less);
        }
    }
}

/// Moves the element at `i` to its place among the sorted elements before it, one of which must not be larger.
fn unguarded_linear_insert<T>(items: &mut [T], mut i: usize, less: &mut impl FnMut(&T, &T) -> bool) {
    while less(&items[i], &items[i - 1]) {
        items.swap(i, i - 1);
        i -= 1;
    }
}

fn heap_sort<T>(items: &mut [T], less: &mut impl FnMut(&T, &T) -> bool) {
    make_heap(items, &mut *less);
    for last in (1..items.len()).rev() {
        items.swap(0, last);
        adjust_heap(&mut items[..last], 0, less);
    }
}

/// `std::make_heap`
pub fn make_heap<T>(items: &mut [T], mut less: impl FnMut(&T, &T) -> bool) {
    if items.len() >= 2 {
        for parent in (0..=(items.len() - 2) / 2).rev() {
            adjust_heap(items, parent, &mut less);
        }
    }
}

/// Appends an item to a heap, like `push_back` followed by `std::push_heap`.
pub fn push_heap<T>(heap: &mut Vec<T>, item: T, mut less: impl FnMut(&T, &T) -> bool) {
    heap.push(item);
    let hole = heap.len() - 1;
    sift_up(heap, hole, 0, &mut less);
}

/// Removes the largest item of a heap, like `std::pop_heap` followed by `pop_back`.
pub fn pop_heap<T>(heap: &mut Vec<T>, mut less: impl FnMut(&T, &T) -> bool) -> Option<T> {
    let last = heap.len().checked_sub(1)?;
    heap.swap(0, last);
    let largest = heap.pop();
    if last > 0 {
        adjust_heap(heap, 0, &mut less);
    }
    largest
}

/// Moves the item at `hole` down to a leaf along the larger children, then up again to its place.
fn adjust_heap<T>(items: &mut [T], mut hole: usize, less: &mut impl FnMut(&T, &T) -> bool) {
    let top = hole;
    let len = items.len();
    let mut child = hole;
    while child < (len - 1) / 2 {
        child = 2 * (child + 1);
        if less(&items[child], &items[child - 1]) {
            child -= 1;
        }
        items.swap(hole, child);
        hole = child;
    }
    if len % 2 == 0 && len >= 2 && child == (len - 2) / 2 {
        child = 2 * child + 1;
        items.swap(hole, child);
        hole = child;
    }
    sift_up(items, hole, top, less);
}

fn sift_up<T>(items: &mut [T], mut hole: usize, top: usize, less: &mut impl FnMut(&T, &T) -> bool) {
    while hole > top {
        let parent = (hole - 1) / 2;
        if !less(&items[parent], &items[hole]) {
            break;
        }
        items.swap(parent, hole);
        hole = parent;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Pseudorandom items with many ties: (key, original position).
    fn items(n: usize, num_keys: u64, seed: u64) -> Vec<(u64, usize)> {
        let mut state = seed;
        (0..n)
            .map(|i| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((state >> 33) % num_keys, i)
            })
            .collect()
    }

    /// Hashes the order of the items' original positions.
    fn order_hash(items: &[(u64, usize)]) -> u64 {
        items.iter().fold(14695981039346656037, |hash, item| (hash ^ item.1 as u64).wrapping_mul(1099511628211))
    }

    /// Items that drive a median-of-3 quicksort into its heap sort fallback.
    fn organ_pipe(n: usize) -> Vec<(u64, usize)> {
        let killer = |i: usize| if i % 2 == 0 { i / 2 } else { n / 2 + i / 2 };
        (0..n).map(|i| ((killer(i) / 3) as u64, i)).collect()
    }

    // The expected values were printed by tests/gcc_algorithms.cpp, which runs GCC's own functions on the same items
    #[test]
    fn sort_orders_ties_like_gcc() {
        let expected = include!("../tests/gcc_sort_hashes.in");
        for (i, &(n, num_keys)) in
            [(5, 2), (16, 3), (17, 3), (40, 4), (100, 7), (1000, 10), (5000, 40)].iter().enumerate()
        {
            let mut sorted = items(n, num_keys, 1 + i as u64);
            sort(&mut sorted, |a, b| a.0 < b.0);
            assert!(sorted.windows(2).all(|pair| pair[0].0 <= pair[1].0));
            assert_eq!(order_hash(&sorted), expected[i], "{n} items with {num_keys} keys");
        }
        let mut sorted = organ_pipe(4096);
        sort(&mut sorted, |a, b| a.0 < b.0);
        assert_eq!(order_hash(&sorted), expected[7]);
    }

    #[test]
    fn heaps_order_ties_like_gcc() {
        let expected = include!("../tests/gcc_heap_hashes.in");
        for (i, &(n, num_keys)) in [(3, 2), (10, 3), (64, 5), (501, 9)].iter().enumerate() {
            let mut heap = items(n, num_keys, 100 + i as u64);
            make_heap(&mut heap, |a, b| a.0 < b.0);
            let mut popped = Vec::new();
            for extra in items(n, num_keys, 200 + i as u64) {
                push_heap(&mut heap, (extra.0, n + extra.1), |a, b| a.0 < b.0);
                popped.extend(pop_heap(&mut heap, |a, b| a.0 < b.0));
            }
            while let Some(item) = pop_heap(&mut heap, |a, b| a.0 < b.0) {
                popped.push(item);
            }
            assert_eq!(popped.len(), 2 * n);
            assert_eq!(order_hash(&popped), expected[i], "{n} items with {num_keys} keys");
        }
    }
}
