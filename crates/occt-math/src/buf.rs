//! Small-buffer storage: OCCT's math_VectorBase keeps up to 32 items and math_DoubleTab up to 64 doubles on the
//! stack and only allocates beyond. Same idea here, so small vectors and matrices never touch the heap.

#[derive(Clone, Debug)]
pub(crate) enum Buf<T: Copy + Default, const N: usize> {
    Inline { len: usize, data: [T; N] },
    Heap(Vec<T>),
}

impl<T: Copy + Default, const N: usize> Buf<T, N> {
    #[inline]
    pub(crate) fn filled(len: usize, v: T) -> Self {
        if len <= N {
            Buf::Inline { len, data: [v; N] }
        } else {
            Buf::Heap(vec![v; len])
        }
    }
    #[inline]
    pub(crate) fn from_slice(s: &[T]) -> Self {
        if s.len() <= N {
            let mut data = [T::default(); N];
            data[..s.len()].copy_from_slice(s);
            Buf::Inline { len: s.len(), data }
        } else {
            Buf::Heap(s.to_vec())
        }
    }
    #[inline(always)]
    pub(crate) fn as_slice(&self) -> &[T] {
        match self {
            Buf::Inline { len, data } => &data[..*len],
            Buf::Heap(v) => v,
        }
    }
    #[inline(always)]
    pub(crate) fn as_mut_slice(&mut self) -> &mut [T] {
        match self {
            Buf::Inline { len, data } => &mut data[..*len],
            Buf::Heap(v) => v,
        }
    }
    /// Keeps the first min(old, new) items; new items are default.
    pub(crate) fn resize(&mut self, new_len: usize) {
        let old = self.as_slice();
        let keep = old.len().min(new_len);
        let mut nb = Self::filled(new_len, T::default());
        nb.as_mut_slice()[..keep].copy_from_slice(&old[..keep]);
        *self = nb;
    }
}
