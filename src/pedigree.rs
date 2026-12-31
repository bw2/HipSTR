//! Nuclear families in a pedigree.

use std::collections::{BTreeSet, HashMap};

use crate::error::die;
use crate::log::Log;
use crate::text_scanner::Scanner;

/// Two parents and their children.
pub struct NuclearFamily {
    pub mother: String,
    pub father: String,
    pub children: Vec<String>,
}

impl NuclearFamily {
    pub fn members(&self) -> impl Iterator<Item = &String> {
        [&self.mother, &self.father].into_iter().chain(&self.children)
    }
}

struct Individual {
    name: String,
    family: String,
    mother: Option<usize>,
    father: Option<usize>,
    children: Vec<usize>,
}

impl Individual {
    fn parents(&self) -> impl Iterator<Item = usize> {
        self.mother.into_iter().chain(self.father)
    }
}

/// Reads a FAM file and finds the nuclear families among the individuals with data and those between them.
pub fn read_nuclear_families(path: &str, samples: &BTreeSet<String>, log: &mut Log) -> Vec<NuclearFamily> {
    let mut individuals = read_individuals(path);
    let order = sort_topologically(&individuals)
        .unwrap_or_else(|| die(&format!("Supplied pedigree file {path} contains cycles")));

    // Remove individuals without data who don't have both an ancestor and a descendant with data
    let has_data: Vec<bool> = individuals.iter().map(|individual| samples.contains(&individual.name)).collect();
    let (mut has_ancestor, mut has_descendant) = (has_data.clone(), has_data);
    for &i in &order {
        has_ancestor[i] |= individuals[i].parents().any(|parent| has_ancestor[parent]);
    }
    for &i in order.iter().rev() {
        has_descendant[i] |= individuals[i].children.iter().any(|&child| has_descendant[child]);
    }
    let is_kept: Vec<bool> = has_ancestor.iter().zip(&has_descendant).map(|(a, b)| *a && *b).collect();
    for individual in &mut individuals {
        individual.mother = individual.mother.filter(|&mother| is_kept[mother]);
        individual.father = individual.father.filter(|&father| is_kept[father]);
        individual.children.retain(|&child| is_kept[child]);
    }

    let mut is_visited = vec![false; individuals.len()];
    let mut families = Vec::new();
    let mut num_others = 0;
    for first in order.into_iter().filter(|&i| is_kept[i]) {
        if is_visited[first] {
            continue;
        }
        is_visited[first] = true;
        let mut component = vec![first];
        let mut num_done = 0;
        while num_done < component.len() {
            let individual = &individuals[component[num_done]];
            num_done += 1;
            for relative in individual.parents().chain(individual.children.iter().copied()) {
                if !std::mem::replace(&mut is_visited[relative], true) {
                    component.push(relative);
                }
            }
        }
        match nuclear_family(&individuals, &component) {
            Some(family) => families.push(family),
            None => num_others += 1,
        }
    }
    log.full(format_args!("Detected {} nuclear families and {num_others} other family structures\n", families.len()));
    families
}

fn read_individuals(path: &str) -> Vec<Individual> {
    let bytes = std::fs::read(path).unwrap_or_else(|_| die(&format!("Failed to open pedigree file {path}")));
    let mut individuals: Vec<Individual> = Vec::new();
    let mut indices: HashMap<String, usize> = HashMap::new();
    for line in String::from_utf8_lossy(&bytes).split_terminator('\n') {
        let mut scanner = Scanner(line);
        let fields = [scanner.word(), scanner.word(), scanner.word(), scanner.word()];
        let [Some(family), Some(child), Some(father), Some(mother)] = fields else {
            die(&format!("Improperly formated .ped pedigree file {path}"))
        };
        if child == "0" {
            die(&format!("Invalid individual id {child}"));
        }
        let [child, mother, father] = [child, mother, father].map(|name| {
            (name != "0").then(|| {
                let index = *indices.entry(name.to_string()).or_insert_with(|| {
                    let (name, family) = (name.to_string(), family.to_string());
                    individuals.push(Individual { name, family, mother: None, father: None, children: Vec::new() });
                    individuals.len() - 1
                });
                if individuals[index].family != family {
                    die(&format!("Inconsistent family IDs detected in FAM file for sample {name}"));
                }
                index
            })
        });
        let child = child.unwrap();
        individuals[child].mother = mother;
        individuals[child].father = father;
        for parent in mother.into_iter().chain(father) {
            individuals[parent].children.push(child);
        }
    }
    individuals
}

/// Sorts individuals so that parents come before their children. None if that's impossible.
fn sort_topologically(individuals: &[Individual]) -> Option<Vec<usize>> {
    let mut num_parents: Vec<usize> = individuals.iter().map(|individual| individual.parents().count()).collect();
    let mut sources: Vec<usize> = (0..individuals.len()).filter(|&i| num_parents[i] == 0).collect();
    let mut order = Vec::with_capacity(individuals.len());
    while let Some(parent) = sources.pop() {
        order.push(parent);
        for &child in &individuals[parent].children {
            if num_parents[child] == 0 {
                let (parent, child) = (&individuals[parent].name, &individuals[child].name);
                die(&format!("Logical error in topological_sort() for parent {parent} and child {child}"));
            }
            num_parents[child] -= 1;
            if num_parents[child] == 0 {
                sources.push(child);
            }
        }
    }
    (order.len() == individuals.len()).then_some(order)
}

/// The nuclear family that a group of related individuals consists of.
fn nuclear_family(individuals: &[Individual], component: &[usize]) -> Option<NuclearFamily> {
    let parents: Vec<usize> =
        component.iter().copied().filter(|&i| individuals[i].parents().next().is_none()).collect();
    let children: Vec<usize> = component.iter().copied().filter(|&i| individuals[i].children.is_empty()).collect();
    if parents.len() != 2 || children.is_empty() || parents.len() + children.len() != component.len() {
        return None;
    }
    let is_child_of_both = |&child: &usize| {
        let (Some(mother), Some(father)) = (individuals[child].mother, individuals[child].father) else { return false };
        [mother, father] == parents[..] || [father, mother] == parents[..]
    };
    if !children.iter().all(is_child_of_both) {
        return None;
    }
    let name_of = |i: usize| individuals[i].name.clone();
    Some(NuclearFamily {
        mother: name_of(individuals[children[0]].mother?),
        father: name_of(individuals[children[0]].father?),
        children: children.into_iter().map(name_of).collect(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::log::Verbosity;

    #[test]
    fn finds_families_among_individuals_with_data() {
        let path = std::env::temp_dir().join(format!("hipstr_pedigree_test_{}.fam", std::process::id()));
        // Family 2 has three generations, but there is no data for the first one
        let lines = "1 child1 dad1 mom1 1 0\n1 child2 dad1 mom1 1 0\n1 dad1 0 0 1 0\n1 mom1 0 0 2 0\n\
                     2 mom2 grandpa grandma 2 0\n2 child3 dad2 mom2 1 0\n3 single 0 0 1 0\n";
        std::fs::write(&path, lines).unwrap();
        let samples = ["child1", "child2", "dad1", "mom1", "mom2", "dad2", "child3", "single"].map(String::from);
        let mut log = Log::new(Verbosity::Full);
        let families = read_nuclear_families(path.to_str().unwrap(), &BTreeSet::from(samples), &mut log);
        std::fs::remove_file(&path).unwrap();
        let mut members: Vec<Vec<&str>> =
            families.iter().map(|family| family.members().map(String::as_str).collect()).collect();
        members.iter_mut().for_each(|names| names[2..].sort());
        members.sort();
        assert_eq!(members, [vec!["mom1", "dad1", "child1", "child2"], vec!["mom2", "dad2", "child3"]]);
        assert_eq!(log.text, "Detected 2 nuclear families and 1 other family structures\n");
    }
}
