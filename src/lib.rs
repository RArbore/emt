use core::fmt::{Display, Formatter, Result};
use core::mem::take;
use std::collections::{BTreeMap, btree_map::Entry};

use num::integer::{div_ceil, div_floor};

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

fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        let t = b;
        b = a % b;
        a = t;
    }
    a.abs()
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct Multiset {
    coeffs: BTreeMap<Id, i64>,
}

impl Multiset {
    pub fn new<I>(coeffs: I) -> Self
    where
        I: IntoIterator<Item = (i64, Id)>,
    {
        Self {
            coeffs: coeffs
                .into_iter()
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

    pub fn coeff_sub(&mut self, a: i64, other: &Multiset, b: i64) {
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

    pub fn normalize(&mut self) {
        if let Some(gcd) = self.coeffs.values().cloned().reduce(gcd) {
            self.div(gcd);
        }
    }

    pub fn is_a_minus_b(&self) -> Option<(Id, Id)> {
        if self.coeffs.len() != 2 {
            return None;
        }
        let (id1, coeff1) = self.coeffs.first_key_value()?;
        let (id2, coeff2) = self.coeffs.last_key_value()?;
        if (*coeff1 == 1 && *coeff2 == -1) || (*coeff1 == -1 && *coeff2 == 1) {
            Some((*id1, *id2))
        } else {
            None
        }
    }

    pub fn canon_by_pivot(&mut self, pivot: usize, row: &Multiset) {
        let coeff = self.coeff(pivot);
        let pivot_coeff = row.coeff(pivot);
        let factor = if pivot_coeff > 0 {
            div_floor(coeff, pivot_coeff)
        } else {
            div_ceil(coeff, pivot_coeff)
        };
        self.coeff_sub(1, row, factor);
    }
}

impl Display for Multiset {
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

#[derive(Debug, Default)]
pub struct MultisetSolver {
    rows_by_pivot: BTreeMap<usize, Multiset>,
    pending_base_unions: Vec<(Id, Id)>,
}

impl MultisetSolver {
    pub fn pending(&mut self) -> &mut Vec<(Id, Id)> {
        &mut self.pending_base_unions
    }
}

impl Display for MultisetSolver {
    fn fmt(&self, f: &mut Formatter<'_>) -> Result {
        for (_, row) in &self.rows_by_pivot {
            write!(f, "{}\n", row)?;
        }
        Ok(())
    }
}

impl GeneralUnionFind for MultisetSolver {
    type Value = Multiset;

    fn canon(&mut self, mut value: Multiset) -> Multiset {
        for (pivot, row) in &self.rows_by_pivot {
            value.canon_by_pivot(*pivot, row);
        }
        value
    }

    fn solve(&mut self, a: Multiset, b: Multiset) {
        let mut eq = a.clone();
        eq.coeff_sub(1, &b, 1);
        eq = self.canon(eq);
        if let Some((idx, coeff)) = eq.coeffs.iter().next() {
            let idx = *idx;
            assert_ne!(*coeff, 0);
            eq.normalize();
            if let Some((id1, id2)) = eq.is_a_minus_b() {
                self.pending_base_unions.push((id1, id2));
            }
            for (_, row) in self.rows_by_pivot.iter_mut() {
                row.canon_by_pivot(idx, &eq);
                if let Some((id1, id2)) = row.is_a_minus_b() {
                    self.pending_base_unions.push((id1, id2));
                }
            }
            self.rows_by_pivot.insert(idx, eq);
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Value {
    Base(Id),
    Multiset(Multiset),
}

#[derive(Debug, Default)]
pub struct CombinedUnionFind {
    base: UnionFind,
    multiset: MultisetSolver,
    count: Id,
}

impl CombinedUnionFind {
    pub fn makeset(&mut self) -> usize {
        let old = self.count;
        self.count += 1;
        old
    }

    pub fn lift_multiset(base: Id) -> Multiset {
        Multiset::new([(1, base)])
    }

    pub fn basify(&mut self, value: Value) -> Id {
        match &value {
            Value::Base(id) => *id,
            Value::Multiset(multiset) => {
                if multiset.coeffs.len() == 1
                    && let Some((id, 1)) = multiset.coeffs.first_key_value()
                {
                    *id
                } else {
                    let id = self.makeset();
                    self.solve(Value::Base(id), value);
                    id
                }
            }
        }
    }
}

impl GeneralUnionFind for CombinedUnionFind {
    type Value = Value;

    fn canon(&mut self, value: Value) -> Value {
        match value {
            Value::Base(id) => Value::Base(self.base.canon(id)),
            Value::Multiset(multiset) => Value::Multiset(self.multiset.canon(multiset)),
        }
    }

    fn solve(&mut self, a: Value, b: Value) {
        match (a, b) {
            (Value::Base(id1), Value::Base(id2)) => {
                self.base.solve(id1, id2);
                self.multiset
                    .solve(Self::lift_multiset(id1), Self::lift_multiset(id2));
            }
            (Value::Base(id), Value::Multiset(multiset))
            | (Value::Multiset(multiset), Value::Base(id)) => {
                self.multiset.solve(Self::lift_multiset(id), multiset);
            }
            (Value::Multiset(multiset1), Value::Multiset(multiset2)) => {
                self.multiset.solve(multiset1, multiset2);
            }
        }
        let base_pending = take(self.multiset.pending());
        for (a, b) in base_pending {
            self.solve(Value::Base(a), Value::Base(b))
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
        let mut eq1 = Multiset::new([(3, 0), (7, 1), (4, 2)]);
        let eq2 = Multiset::new([(5, 1), (4, 2), (2, 3)]);
        let eq3 = Multiset::new([(3, 0), (2, 1), (-2, 3)]);
        eq1.coeff_sub(1, &eq2, 1);
        assert_eq!(eq1, eq3);
    }

    #[test]
    fn lin2() {
        let mut solver = MultisetSolver::default();
        let eq1 = Multiset::new([(1, 0), (1, 1)]);
        assert_eq!(eq1, solver.canon(eq1.clone()));
        let eq2 = Multiset::new([(1, 1), (1, 2)]);
        solver.solve(eq1.clone(), eq2.clone());
        let eq3 = solver.canon(eq1);
        let eq4 = solver.canon(eq2);
        assert_eq!(eq3, eq4);
    }

    #[test]
    fn lin3() {
        let mut solver = MultisetSolver::default();
        solver.solve(Multiset::new([(1, 1)]), Multiset::new([(1, 2)]));
        solver.solve(Multiset::new([(1, 2)]), Multiset::new([(1, 3)]));
        solver.solve(Multiset::new([(1, 2)]), Multiset::new([(1, 1)]));
        solver.solve(Multiset::new([(1, 3)]), Multiset::new([(1, 1)]));
        solver.solve(Multiset::new([(1, 4)]), Multiset::new([(1, 5)]));
        assert_eq!(
            solver.canon(Multiset::new([(1, 1), (3, 3), (5, 4)])),
            Multiset::new([(4, 3), (5, 5)])
        );
    }

    #[test]
    fn lin4() {
        let mut solver = MultisetSolver::default();
        let eq1 = Multiset::new([(2, 0), (2, 1)]);
        assert_eq!(eq1, solver.canon(eq1.clone()));
        let eq2 = Multiset::new([(-4, 1), (6, 2)]);
        solver.solve(eq1.clone(), eq2.clone());
        let eq3 = solver.canon(eq1);
        let eq4 = solver.canon(eq2);
        assert_eq!(eq3, eq4);
        let eq5 = Multiset::new([(1, 0), (1, 1)]);
        let eq6 = solver.canon(eq5);
        assert_eq!(eq6, Multiset::new([(-2, 1), (3, 2)]));
        let eq7 = Multiset::new([(3, 0), (1, 1)]);
        let eq8 = solver.canon(eq7.clone());
        assert_eq!(eq8, Multiset::new([(-8, 1), (9, 2)]));
        let eq9 = Multiset::new([(-3, 0), (1, 1)]);
        let eq10 = solver.canon(eq9);
        assert_eq!(eq10, Multiset::new([(10, 1), (-9, 2)]));
    }

    #[test]
    fn lin5() {
        let mut solver = MultisetSolver::default();
        let eq1 = Multiset::new([(3, 0), (4, 1)]);
        let eq2 = Multiset::new([(5, 0), (1, 1)]);
        solver.solve(eq1, eq2);
        let eq3 = Multiset::new([(1, 0)]);
        let eq4 = solver.canon(eq3.clone());
        assert_eq!(eq3, eq4);
        let eq5 = Multiset::new([(3, 0)]);
        let eq6 = solver.canon(eq5);
        assert_eq!(eq6, Multiset::new([(1, 0), (3, 1)]));
    }

    #[test]
    fn combined1() {
        let mut solver = CombinedUnionFind::default();
        let eq1 = Multiset::new([(1, 1), (1, 2)]);
        let eq2 = Multiset::new([(1, 3), (1, 4)]);
        solver.solve(Value::Multiset(eq1), Value::Multiset(eq2));
        assert_ne!(solver.canon(Value::Base(1)), solver.canon(Value::Base(3)));
        solver.solve(Value::Base(2), Value::Base(4));
        assert_eq!(
            solver.canon(Value::Multiset(Multiset::new([(1, 1)]))),
            solver.canon(Value::Multiset(Multiset::new([(1, 3)])))
        );
        assert_eq!(solver.canon(Value::Base(1)), solver.canon(Value::Base(3)));
    }
}
