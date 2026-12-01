use core::fmt::{Display, Formatter, Result};
use std::collections::{btree_map::Entry, BTreeMap};

pub trait GeneralUnionFind {
    type Value;

    fn canon(&mut self, value: Self::Value) -> Self::Value;
    fn solve(&mut self, a: Self::Value, b: Self::Value);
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
}

impl GeneralUnionFind for UnionFind {
    type Value = Id;

    fn canon(&mut self, mut id: Id) -> Id {
        let mut p = self.parent(id);
        while p != id {
            let gp = self.parent(p);
            self.set_parent(id, gp);
            id = p;
            p = gp;
        }
        id
    }

    fn solve(&mut self, mut a: Id, mut b: Id) {
        a = self.canon(a);
        b = self.canon(b);
        if a > b {
            self.set_parent(a, b);
        } else {
            self.set_parent(b, a);
        }
    }
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct LinearCombination {
    coeffs: BTreeMap<Id, i64>,
}

impl LinearCombination {
    pub fn new<I>(coeffs: I) -> Self
    where
        I: Iterator<Item = (i64, Id)>,
    {
        Self {
            coeffs: coeffs
                .map(|(coeff, id)| {
                    assert_ne!(coeff, 0);
                    (id, coeff)
                })
                .collect(),
        }
    }

    pub fn coeff(&self, idx: usize) -> i64 {
        self.coeffs.get(&idx).cloned().unwrap_or(0)
    }

    pub fn coeff_sub(&mut self, a: i64, other: &LinearCombination, b: i64) {
        for (id, coeff) in &other.coeffs {
            let entry = self.coeffs.entry(*id);
            let occupied = match entry {
                Entry::Vacant(vacant) => vacant.insert_entry(b * -coeff),
                Entry::Occupied(mut occupied) => {
                    let value = occupied.get_mut();
                    *value = a * *value - b * coeff;
                    occupied
                }
            };
            if *occupied.get() == 0 {
                occupied.remove();
            }
        }
    }

    pub fn div(&mut self, factor: i64) {
        for (_, coeff) in self.coeffs.iter_mut() {
            assert_eq!(*coeff % factor, 0);
            *coeff /= factor;
        }
    }
}

impl Display for LinearCombination {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        let mut first = true;
        for (idx, coeff) in &self.coeffs {
            if !first {
                write!(f, " + ")?;
            }
            first = false;
            write!(f, "{} v{}", coeff, idx)?;
        }
        Ok(())
    }
}

fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        let t = b;
        b = a % b;
        a = t;
    }
    a.abs()
}

#[derive(Debug, Default)]
pub struct LinearSolver {
    rows_by_pivot: BTreeMap<usize, LinearCombination>,
}

impl Display for LinearSolver {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        for (_, row) in &self.rows_by_pivot {
            write!(f, "{}\n", row)?;
        }
        Ok(())
    }
}

impl GeneralUnionFind for LinearSolver {
    type Value = LinearCombination;

    fn canon(&mut self, mut value: LinearCombination) -> LinearCombination {
        let mut acc_mul = 1;
        for (pivot, row) in &self.rows_by_pivot {
            let coeff = value.coeff(*pivot);
            if coeff != 0 {
                let pivot_coeff = row.coeff(*pivot);
                let gcd = gcd(coeff, pivot_coeff);
                value.coeff_sub(pivot_coeff / gcd, row, coeff / gcd);
                acc_mul *= pivot_coeff / gcd;
            }
        }
        value.div(acc_mul);
        value
    }

    fn solve(&mut self, a: LinearCombination, b: LinearCombination) {
        let mut eq = a.clone();
        eq.coeff_sub(1, &b, 1);
        eq = self.canon(eq);
        for (idx, coeff) in &eq.coeffs {
            assert_ne!(*coeff, 0);
            self.rows_by_pivot.insert(*idx, eq.clone());
            return;
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::*;

    #[test]
    fn uf1() {
        let mut uf = UnionFind::default();
        for i in 0..10 {
            assert_eq!(uf.canon(i), i);
        }
        for i in 0..5 {
            uf.solve(2 * i, 2 * i + 1);
        }
        for i in 0..5 {
            assert_eq!(uf.canon(2 * i), uf.canon(2 * i + 1));
        }
        for i in 0..5 {
            assert_ne!(uf.canon(2 * i + 1), uf.canon(2 * i + 2));
        }
    }

    #[test]
    fn gcd1() {
        assert_eq!(gcd(6, 2), 2);
        assert_eq!(gcd(6, 4), 2);
        assert_eq!(gcd(8, 12), 4);
        assert_eq!(gcd(6, 12), 6);
        assert_eq!(gcd(6, 15), 3);
        assert_eq!(gcd(7, 22), 1);
        assert_eq!(gcd(-7, 22), 1);
        assert_eq!(gcd(22, -7), 1);
        assert_eq!(gcd(7, -22), 1);
        assert_eq!(gcd(-22, -7), 1);
        assert_eq!(gcd(-7, -22), 1);
        assert_eq!(gcd(-22, 7), 1);
        assert_eq!(gcd(6, -15), 3);
        assert_eq!(gcd(-6, -15), 3);
        assert_eq!(gcd(-6, 15), 3);
        assert_eq!(gcd(-15, 6), 3);
        assert_eq!(gcd(-15, -6), 3);
        assert_eq!(gcd(15, -6), 3);
        assert_eq!(gcd(15, 0), 15);
    }

    #[test]
    fn lin1() {
        let mut eq1 = LinearCombination::new([(3, 0), (7, 1), (4, 2)].into_iter());
        let eq2 = LinearCombination::new([(5, 1), (4, 2), (2, 3)].into_iter());
        let eq3 = LinearCombination::new([(3, 0), (2, 1), (-2, 3)].into_iter());
        eq1.coeff_sub(1, &eq2, 1);
        assert_eq!(eq1, eq3);
    }

    #[test]
    fn lin2() {
        let mut solver = LinearSolver::default();
        let eq1 = LinearCombination::new([(1, 0), (1, 1)].into_iter());
        assert_eq!(eq1, solver.canon(eq1.clone()));
        let eq2 = LinearCombination::new([(1, 1), (1, 2)].into_iter());
        solver.solve(eq1.clone(), eq2.clone());
        let eq3 = solver.canon(eq1);
        let eq4 = solver.canon(eq2);
        assert_eq!(eq3, eq4);
    }

    #[test]
    fn lin3() {
        let mut solver = LinearSolver::default();
        solver.solve(
            LinearCombination::new([(1, 1)].into_iter()),
            LinearCombination::new([(1, 2)].into_iter()),
        );
        solver.solve(
            LinearCombination::new([(1, 2)].into_iter()),
            LinearCombination::new([(1, 3)].into_iter()),
        );
        solver.solve(
            LinearCombination::new([(1, 2)].into_iter()),
            LinearCombination::new([(1, 1)].into_iter()),
        );
        solver.solve(
            LinearCombination::new([(1, 3)].into_iter()),
            LinearCombination::new([(1, 1)].into_iter()),
        );
        solver.solve(
            LinearCombination::new([(1, 4)].into_iter()),
            LinearCombination::new([(1, 5)].into_iter()),
        );
        assert_eq!(
            solver.canon(LinearCombination::new([(1, 1), (3, 3), (5, 5)].into_iter())),
            LinearCombination::new([(4, 3), (5, 5)].into_iter())
        );
    }

    #[test]
    fn lin4() {
        let mut solver = LinearSolver::default();
        let eq1 = LinearCombination::new([(2, 0), (2, 1)].into_iter());
        assert_eq!(eq1, solver.canon(eq1.clone()));
        let eq2 = LinearCombination::new([(-4, 1), (6, 2)].into_iter());
        solver.solve(eq1.clone(), eq2.clone());
        let eq3 = solver.canon(eq1);
        let eq4 = solver.canon(eq2);
        assert_eq!(eq3, eq4);
        let eq5 = LinearCombination::new([(1, 0), (1, 1)].into_iter());
        let eq6 = solver.canon(eq5);
        assert_eq!(eq6, LinearCombination::new([(-2, 1), (3, 2)].into_iter()));
    }
}
