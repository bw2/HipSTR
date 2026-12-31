//! Assembly of the sequences next to a repeat with a de Bruijn graph.

use std::collections::HashMap;

use crate::gcc_algorithms::{pop_heap, push_heap};

struct Node<'a> {
    kmer: &'a [u8],
    /// Indices of edges
    incoming: Vec<usize>,
    outgoing: Vec<usize>,
}

struct Edge {
    from: usize,
    to: usize,
    weight: i32,
}

/// A graph of the k-mers in the reference sequence and in reads.
pub struct DebruijnGraph<'a> {
    k: usize,
    nodes: Vec<Node<'a>>,
    edges: Vec<Edge>,
    node_ids: HashMap<&'a [u8], usize>,
    /// The first and the last k-mer of the reference sequence
    source: usize,
    sink: usize,
    num_reference_edges: usize,
    num_sequences: i32,
}

/// The smallest k from `min_k` to `max_k` for which no k-mer occurs twice in the sequence.
pub fn smallest_unique_k(sequence: &[u8], min_k: usize, max_k: usize) -> Option<usize> {
    let max_k = max_k.min(sequence.len().saturating_sub(1));
    (min_k..=max_k).find(|&k| {
        let mut kmers: Vec<&[u8]> = sequence.windows(k).collect();
        kmers.sort_unstable();
        kmers.windows(2).all(|pair| pair[0] != pair[1])
    })
}

impl<'a> DebruijnGraph<'a> {
    /// Creates a graph of the reference sequence, which has to be longer than k.
    pub fn new(k: usize, reference: &'a [u8]) -> Self {
        assert!(reference.len() > k);
        let mut graph = DebruijnGraph {
            k,
            nodes: Vec::new(),
            edges: Vec::new(),
            node_ids: HashMap::new(),
            source: 0,
            sink: 0,
            num_reference_edges: 0,
            num_sequences: 0,
        };
        graph.add_sequence(reference, 2);
        graph.sink = graph.node_ids[&reference[reference.len() - k..]];
        graph.num_reference_edges = graph.edges.len();
        graph
    }

    /// Adds the k-mers of a sequence. Sequences with only one k-mer are ignored.
    pub fn add_sequence(&mut self, sequence: &'a [u8], weight: i32) {
        if sequence.len() <= self.k {
            return;
        }
        self.num_sequences += 1;
        let mut previous = self.node_id(&sequence[..self.k]);
        for kmer in sequence.windows(self.k).skip(1) {
            let next = self.node_id(kmer);
            let existing = self.nodes[next].incoming.iter().copied().find(|&edge| self.edges[edge].from == previous);
            if let Some(edge) = existing {
                self.edges[edge].weight += weight;
            } else {
                let edge = self.edges.len();
                self.edges.push(Edge { from: previous, to: next, weight });
                self.nodes[previous].outgoing.push(edge);
                self.nodes[next].incoming.push(edge);
            }
            previous = next;
        }
    }

    fn node_id(&mut self, kmer: &'a [u8]) -> usize {
        *self.node_ids.entry(kmer).or_insert_with(|| {
            self.nodes.push(Node { kmer, incoming: Vec::new(), outgoing: Vec::new() });
            self.nodes.len() - 1
        })
    }

    /// Removes edges that few sequences support, except for those of the reference sequence. Removes nodes without edges.
    pub fn prune(&mut self, min_frequency: f64, min_weight: i32) {
        let min_weight = min_weight.max((min_frequency * self.num_sequences as f64).ceil() as i32);
        let DebruijnGraph { nodes, edges, node_ids, source, sink, num_reference_edges, .. } = self;
        let is_kept = |edge: &usize| *edge < *num_reference_edges || edges[*edge].weight >= min_weight;
        for node in nodes.iter_mut() {
            node.incoming.retain(is_kept);
            node.outgoing.retain(is_kept);
        }
        node_ids.retain(|_, id| {
            let node = &nodes[*id];
            !node.incoming.is_empty() || !node.outgoing.is_empty() || id == source || id == sink
        });
    }

    pub fn has_cycles(&self) -> bool {
        let mut num_parents: Vec<usize> = self.nodes.iter().map(|node| node.incoming.len()).collect();
        let mut sources: Vec<usize> = (0..self.nodes.len()).filter(|&node| num_parents[node] == 0).collect();
        let mut num_sorted = 0;
        while let Some(node) = sources.pop() {
            num_sorted += 1;
            for &edge in &self.nodes[node].outgoing {
                let child = self.edges[edge].to;
                num_parents[child] -= 1;
                if num_parents[child] == 0 {
                    sources.push(child);
                }
            }
        }
        num_sorted < self.nodes.len()
    }

    /// Whether all paths can start at the first and end at the last k-mer of the reference sequence.
    pub fn has_valid_ends(&self) -> bool {
        let (source, sink) = (&self.nodes[self.source], &self.nodes[self.sink]);
        !source.outgoing.is_empty()
            && source.incoming.is_empty()
            && !sink.incoming.is_empty()
            && sink.outgoing.is_empty()
    }

    /// The nodes whose k-mers differ from that of the given node at one position.
    fn neighbors(&self, node: usize) -> Vec<usize> {
        let mut kmer = self.nodes[node].kmer.to_vec();
        let mut neighbors = Vec::new();
        for i in 0..kmer.len() {
            let original = kmer[i];
            for base in *b"ACGT" {
                if base != original {
                    kmer[i] = base;
                    neighbors.extend(self.node_ids.get(&kmer[..]));
                }
            }
            kmer[i] = original;
        }
        neighbors
    }

    /// Finds up to `max_paths` paths from the first to the last k-mer of the reference sequence, in the order of the smallest
    /// weight of their edges. Ends with one mismatch are allowed. Returns the sequences of the paths and these weights.
    pub fn best_paths(&self, max_paths: usize) -> Vec<(Vec<u8>, i32)> {
        struct Path {
            parent: Option<usize>,
            node: usize,
        }
        let mut sources = self.neighbors(self.source);
        sources.retain(|&node| self.nodes[node].incoming.is_empty());
        sources.insert(0, self.source);
        let mut sinks = self.neighbors(self.sink);
        sinks.retain(|&node| self.nodes[node].outgoing.is_empty());
        sinks.push(self.sink);

        let mut paths: Vec<Path> = Vec::new();
        let mut heap: Vec<(i32, usize)> = Vec::new();
        let has_lower_weight = |a: &(i32, usize), b: &(i32, usize)| a.0 < b.0;
        for node in sources {
            paths.push(Path { parent: None, node });
            push_heap(&mut heap, (1000000, paths.len() - 1), has_lower_weight);
        }
        let mut best_paths = Vec::new();
        while best_paths.len() < max_paths {
            let Some((weight, path)) = pop_heap(&mut heap, has_lower_weight) else { break };
            let node = paths[path].node;
            if sinks.contains(&node) {
                let first_bases = std::iter::successors(paths[path].parent, |&parent| paths[parent].parent);
                let mut sequence: Vec<u8> = first_bases.map(|parent| self.nodes[paths[parent].node].kmer[0]).collect();
                sequence.reverse();
                sequence.extend(self.nodes[node].kmer);
                best_paths.push((sequence, weight));
            }
            for &edge in &self.nodes[node].outgoing {
                let edge = &self.edges[edge];
                paths.push(Path { parent: Some(path), node: edge.to });
                push_heap(&mut heap, (weight.min(edge.weight), paths.len() - 1), has_lower_weight);
            }
        }
        best_paths
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn smallest_k_makes_all_kmers_unique() {
        assert_eq!(smallest_unique_k(b"ACGTTACGTG", 3, 9), Some(5));
        assert_eq!(smallest_unique_k(b"ACGTTACGTG", 6, 9), Some(6));
        assert_eq!(smallest_unique_k(b"ACGTTACGTG", 3, 4), None);
        assert_eq!(smallest_unique_k(b"ACG", 3, 9), None);
        // The graph has a cycle exactly if a k-mer occurs twice
        assert!(DebruijnGraph::new(4, b"ACGTTACGTG").has_cycles());
        assert!(!DebruijnGraph::new(5, b"ACGTTACGTG").has_cycles());
    }

    #[test]
    fn paths_include_supported_variants_only() {
        let reference = b"ACGTTGCAAGTCCTA";
        let variant = b"ACGTTGCTAGTCCTA";
        let error = b"ACGTTGCAAGACCTA";
        let mut graph = DebruijnGraph::new(4, reference);
        for sequence in [&reference[..], variant, variant, variant, error] {
            graph.add_sequence(sequence, 1);
        }
        graph.prune(0.02, 2);
        assert!(!graph.has_cycles() && graph.has_valid_ends());
        assert_eq!(graph.best_paths(10), [(reference.to_vec(), 3), (variant.to_vec(), 3)]);
    }
}
