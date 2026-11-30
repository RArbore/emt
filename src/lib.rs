use core::mem::swap;
use std::collections::{btree_map::Entry, BTreeMap};

pub trait GeneralUnionFind {
    type Value;

    fn canon(&mut self, value: Self::Value) -> Self::Value;
    fn solve(&mut self, a: Self::Value, b: Self::Value) -> Self::Value;
}

pub type Id = usize;

#[derive(Debug, Default)]
pub struct UnionFind {
    parents: BTreeMap<Id, Id>,
}

impl UnionFind {
    fn parent(&self, id: Id) -> Id {
        self.parents.get(&id).cloned().unwrap_or(id)
    }

    fn set_parent(&mut self, id: Id, parent: Id) {
        if id != parent {
            self.parents.insert(id, parent);
        }
    }

    pub fn find(&mut self, mut id: Id) -> Id {
        let mut p = self.parent(id);
        while p != id {
            let gp = self.parent(p);
            self.set_parent(id, gp);
            id = p;
            p = gp;
        }
        id
    }

    pub fn union(&mut self, mut a: Id, mut b: Id) -> Id {
        a = self.find(a);
        b = self.find(b);
        if a > b {
            swap(&mut a, &mut b);
        }
        self.set_parent(b, a);
        a
    }
}

impl GeneralUnionFind for UnionFind {
    type Value = Id;

    fn canon(&mut self, id: Id) -> Id {
        self.find(id)
    }

    fn solve(&mut self, a: Id, b: Id) -> Id {
        self.union(a, b)
    }
}

#[derive(Debug, Default, PartialEq, Eq)]
pub struct LinearCombination {
    coeffs: BTreeMap<Id, i64>,
}

impl LinearCombination {
    pub fn new<I>(coeffs: I) -> Self
    where
        I: Iterator<Item = (i64, Id)>,
    {
        Self {
            coeffs: coeffs.map(|(coeff, id)| (id, coeff)).collect(),
        }
    }

    pub fn sub(&mut self, other: &LinearCombination) {
        for (id, coeff) in &other.coeffs {
            let entry = self.coeffs.entry(*id);
            let occupied = match entry {
                Entry::Vacant(vacant) => vacant.insert_entry(-coeff),
                Entry::Occupied(mut occupied) => {
                    *occupied.get_mut() -= coeff;
                    occupied
                }
            };
            if *occupied.get() == 0 {
                occupied.remove();
            }
        }
    }
}

#[derive(Debug, Default)]
pub struct LinearSolver {}

#[cfg(test)]
mod tests {
    use crate::*;

    #[test]
    fn uf1() {
        let mut uf = UnionFind::default();
        for i in 0..10 {
            assert_eq!(uf.find(i), i);
        }
        for i in 0..5 {
            uf.union(2 * i, 2 * i + 1);
        }
        for i in 0..5 {
            assert_eq!(uf.find(2 * i), uf.find(2 * i + 1));
        }
        for i in 0..5 {
            assert_ne!(uf.find(2 * i + 1), uf.find(2 * i + 2));
        }
    }

    #[test]
    fn lin1() {
        let mut eq1 = LinearCombination::new([(3, 0), (7, 1), (4, 2)].into_iter());
        let eq2 = LinearCombination::new([(5, 1), (4, 2), (2, 3)].into_iter());
        let eq3 = LinearCombination::new([(3, 0), (2, 1), (-2, 3)].into_iter());
        eq1.sub(&eq2);
        assert_eq!(eq1, eq3);
    }
}
