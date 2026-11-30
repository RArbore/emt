use core::mem::swap;
use std::collections::HashMap;

pub type Id = usize;

#[derive(Debug, Default)]
pub struct UnionFind {
    parents: HashMap<Id, Id>,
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
}
