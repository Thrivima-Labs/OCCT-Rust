//! TopTools maps under removal: RemoveFromIndex / RemoveKey / RemoveLast against a plain vector that does what
//! NCollection_IndexedMap does (the last key takes the removed key's index), after every step, through long random
//! runs that wrap around the table and remove from the middle of probe runs.
use occt_topo::topods::{Builder, Shape};
use occt_topo::{IndexedDataMapOfShape, IndexedMapOfShape, MapOfShape};

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

fn vertices(n: usize) -> Vec<Shape> {
    let b = Builder;
    (0..n).map(|i| b.make_vertex(&occt_gp::Pnt::new(i as f64, 0., 0.), 1e-7).into()).collect()
}

fn check(m: &IndexedMapOfShape, model: &[Shape], pool: &[Shape]) {
    assert_eq!(m.extent(), model.len());
    for (i, k) in model.iter().enumerate() {
        assert!(m.find_key(i + 1).is_same(k), "index {} holds another key", i + 1);
        assert_eq!(m.find_index(k), i + 1);
    }
    for k in pool {
        if !model.iter().any(|x| x.is_same(k)) {
            assert_eq!(m.find_index(k), 0, "a removed key is still found");
        }
    }
}

#[test]
fn indexed_map_removals_keep_occt_indices() {
    let pool = vertices(400);
    for seed in 1..=6u64 {
        let mut rng = Lcg(seed);
        let mut m = IndexedMapOfShape::new();
        let mut model: Vec<Shape> = Vec::new();
        for step in 0..4000 {
            match rng.below(10) {
                0..=4 => {
                    let k = &pool[rng.below(pool.len())];
                    let i = m.add(k);
                    match model.iter().position(|x| x.is_same(k)) {
                        Some(p) => assert_eq!(i, p + 1),
                        None => {
                            model.push(k.clone());
                            assert_eq!(i, model.len());
                        }
                    }
                }
                5..=6 if !model.is_empty() => {
                    let i = 1 + rng.below(model.len());
                    m.remove_from_index(i);
                    let last = model.len() - 1;
                    model.swap(i - 1, last);
                    model.pop();
                }
                7..=8 => {
                    let k = &pool[rng.below(pool.len())];
                    let was = model.iter().position(|x| x.is_same(k));
                    assert_eq!(m.remove_key(k), was.is_some());
                    if let Some(p) = was {
                        let last = model.len() - 1;
                        model.swap(p, last);
                        model.pop();
                    }
                }
                _ => {
                    m.remove_last();
                    model.pop();
                }
            }
            if step % 37 == 0 {
                check(&m, &model, &pool);
            }
        }
        check(&m, &model, &pool);
    }
}

#[test]
fn indexed_data_map_removals_keep_values_with_keys() {
    let pool = vertices(300);
    let mut rng = Lcg(99);
    let mut m: IndexedDataMapOfShape<usize> = IndexedDataMapOfShape::default();
    let mut model: Vec<(Shape, usize)> = Vec::new();
    for step in 0..5000 {
        if rng.below(3) != 0 {
            let id = rng.below(pool.len());
            if !model.iter().any(|(k, _)| k.is_same(&pool[id])) {
                m.add(&pool[id], id);
                model.push((pool[id].clone(), id));
            }
        } else if !model.is_empty() {
            let i = 1 + rng.below(model.len());
            m.remove_from_index(i);
            let last = model.len() - 1;
            model.swap(i - 1, last);
            model.pop();
        }
        if step % 41 == 0 || step == 4999 {
            assert_eq!(m.extent(), model.len());
            for (i, (k, v)) in model.iter().enumerate() {
                assert_eq!(m.find_index(k), i + 1);
                assert_eq!(m.seek(k), Some(v));
            }
        }
    }
}

/// Emptying a big set one key at a time: each removal must cost the length of its probe run, not the size of the
/// map (rebuilding the table on every removal made this quadratic: BRep_Tool::IsClosed on a shell of many faces).
#[test]
fn emptying_a_big_set_is_linear() {
    let pool = vertices(200_000);
    let mut m = MapOfShape::new();
    for k in &pool {
        assert!(m.add(k));
    }
    let t = std::time::Instant::now();
    let n = pool.len();
    for k in pool.iter().rev().step_by(2) {
        assert!(m.remove(k));
    }
    for (i, k) in pool.iter().enumerate() {
        let removed_first = (n - 1 - i).is_multiple_of(2);
        assert_eq!(m.remove(k), !removed_first);
    }
    assert!(m.is_empty());
    eprintln!("200,000 removals: {:?}", t.elapsed());
}
