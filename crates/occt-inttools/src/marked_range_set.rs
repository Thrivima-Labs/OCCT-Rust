//! Port of `IntTools_MarkedRangeSet.{hxx,cxx}` (OCCT 8.0.2).
//!
//! Indices passed to and returned from this type are 1-based, matching OCCT's `NCollection_Sequence`.

use crate::range::Range;

/// Continuous set of ranges marked with integer flags.
#[derive(Debug, Clone, Default)]
pub struct MarkedRangeSet {
    my_range_set_storer: Vec<f64>,
    my_range_number: i32,
    my_flags: Vec<i32>,
    my_found_indices: Vec<i32>,
}

impl MarkedRangeSet {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_boundaries(first: f64, last: f64, init_flag: i32) -> Self {
        let mut s = Self::new();
        s.set_boundaries(first, last, init_flag);
        s
    }

    pub fn from_ranges(sorted_array: &[f64], init_flag: i32) -> Self {
        let mut s = Self::new();
        s.set_ranges(sorted_array, init_flag);
        s
    }

    pub fn set_boundaries(&mut self, first: f64, last: f64, init_flag: i32) {
        self.my_range_set_storer.clear();
        self.my_range_set_storer.push(first);
        self.my_range_set_storer.push(last);
        self.my_range_number = 1;
        self.my_flags.clear();
        self.my_flags.push(init_flag);
    }

    pub fn set_ranges(&mut self, sorted_array: &[f64], init_flag: i32) {
        self.my_range_set_storer.clear();
        self.my_flags.clear();
        self.my_range_set_storer.extend_from_slice(sorted_array);
        self.my_range_number = self.my_range_set_storer.len() as i32 - 1;
        for _ in 1..=self.my_range_number {
            self.my_flags.push(init_flag);
        }
    }

    pub fn insert_range(&mut self, first: f64, last: f64, flag: i32) -> bool {
        let mut idx1 = self.get_index_lower(first, true);
        if idx1 == 0 {
            return false;
        }
        let mut idx2 = self.get_index_lower(last, false);
        if idx2 == 0 {
            return false;
        }
        if idx2 < idx1 {
            std::mem::swap(&mut idx1, &mut idx2);
            if last < first {
                return false;
            }
        }

        let are_equal = idx1 == idx2;
        let prev_flag = self.my_flags[(idx1 - 1) as usize];

        // InsertAfter(idx1, first) in 1-based sequence == insert at index idx1 in 0-based Vec.
        self.my_range_set_storer.insert(idx1 as usize, first);
        idx2 += 1;
        self.my_flags.insert(idx1 as usize, flag);
        self.my_range_number = self.my_range_set_storer.len() as i32 - 1;

        self.my_range_set_storer.insert(idx2 as usize, last);

        if are_equal {
            self.my_flags.insert(idx2 as usize, prev_flag);
        } else {
            // InsertBefore(idx2, flag) in 1-based sequence == insert at index idx2 - 1 in 0-based Vec.
            self.my_flags.insert((idx2 - 1) as usize, flag);
        }

        if !are_equal {
            idx1 += 1;
            idx2 += 1;
            for i in idx1..idx2 {
                self.my_flags[(i - 1) as usize] = flag;
            }
        }

        self.my_range_number = self.my_range_set_storer.len() as i32 - 1;
        true
    }

    pub fn insert_range_obj(&mut self, r: &Range, flag: i32) -> bool {
        self.insert_range(r.first(), r.last(), flag)
    }

    pub fn insert_range_at(&mut self, first: f64, last: f64, flag: i32, index: i32) -> bool {
        const TOL: f64 = 1.0e-15;
        let mut an_index = index;
        if index <= 0 || index > self.my_range_number {
            return false;
        }
        let i0 = (index - 1) as usize;
        if first < self.my_range_set_storer[i0]
            || last > self.my_range_set_storer[i0 + 1]
            || (first - last).abs() < TOL
        {
            return self.insert_range(first, last, flag);
        }
        let prev_flag = self.my_flags[(an_index - 1) as usize];
        let ai0 = (an_index - 1) as usize;
        if (first - self.my_range_set_storer[ai0]).abs() > TOL
            && (first - self.my_range_set_storer[ai0 + 1]).abs() > TOL
        {
            self.my_range_set_storer.insert(an_index as usize, first);
            self.my_flags.insert(an_index as usize, flag);
            an_index += 1;
            self.my_range_number = self.my_range_set_storer.len() as i32 - 1;
        } else {
            self.my_flags[(an_index - 1) as usize] = flag;
        }

        let ai0 = (an_index - 1) as usize;
        if (last - self.my_range_set_storer[ai0]).abs() > TOL
            && (last - self.my_range_set_storer[ai0 + 1]).abs() > TOL
        {
            self.my_range_set_storer.insert(an_index as usize, last);
            self.my_range_number = self.my_range_set_storer.len() as i32 - 1;
            self.my_flags.insert(an_index as usize, prev_flag);
        }
        true
    }

    pub fn insert_range_obj_at(&mut self, r: &Range, flag: i32, index: i32) -> bool {
        self.insert_range_at(r.first(), r.last(), flag, index)
    }

    #[inline]
    pub fn set_flag(&mut self, index: i32, flag: i32) {
        self.my_flags[(index - 1) as usize] = flag;
    }

    #[inline]
    pub fn flag(&self, index: i32) -> i32 {
        self.my_flags[(index - 1) as usize]
    }

    pub fn get_index(&self, value: f64) -> i32 {
        if self.my_range_set_storer.is_empty() || value < self.my_range_set_storer[0] {
            return 0;
        }
        for i in 2..=self.my_range_set_storer.len() {
            if value <= self.my_range_set_storer[i - 1] {
                return (i - 1) as i32;
            }
        }
        0
    }

    pub fn get_indices(&mut self, value: f64) -> &[i32] {
        self.my_found_indices.clear();
        if self.my_range_set_storer.is_empty() || value < self.my_range_set_storer[0] {
            return &self.my_found_indices;
        }
        let mut found = false;
        for i in 2..=self.my_range_set_storer.len() {
            if found {
                if value >= self.my_range_set_storer[i - 2] {
                    self.my_found_indices.push((i - 1) as i32);
                } else {
                    break;
                }
            } else if value <= self.my_range_set_storer[i - 1] {
                self.my_found_indices.push((i - 1) as i32);
                found = true;
            }
        }
        &self.my_found_indices
    }

    pub fn get_index_lower(&self, value: f64, use_lower: bool) -> i32 {
        if self.my_range_set_storer.is_empty() {
            return 0;
        }
        let first = self.my_range_set_storer[0];
        if (use_lower && value < first) || (!use_lower && value <= first) {
            return 0;
        }
        for i in 2..=self.my_range_set_storer.len() {
            let v = self.my_range_set_storer[i - 1];
            if (use_lower && value < v) || (!use_lower && value <= v) {
                return (i - 1) as i32;
            }
        }
        0
    }

    #[inline]
    pub fn length(&self) -> i32 {
        self.my_range_number
    }

    #[inline]
    pub fn range(&self, index: i32) -> Range {
        let i0 = (index - 1) as usize;
        Range::new(self.my_range_set_storer[i0], self.my_range_set_storer[i0 + 1])
    }
}
