//! The core-count setting and the parallel loop shared by the kernel crates.
//!
//! This stands where OCCT has `OSD_Parallel`, `OSD_ThreadPool` and `BOPTools_Parallel`. It uses only `std`.
//!
//! [`map_mut`] returns its results in the order of the items, whatever the number of threads, so an algorithm whose
//! items do not depend on each other gives the same answer on one core and on all of them.

use std::any::Any;
use std::cell::Cell;
use std::iter::Enumerate;
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
use std::slice::IterMut;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Mutex, MutexGuard, OnceLock, PoisonError};
use std::thread::{self, Scope};
use std::time::{Duration, Instant};

/// The environment variable that sets the number of threads when the program does not.
pub const THREADS_VAR: &str = "OCCT_THREADS";

/// 0 means "not set": use the environment variable, else every core.
static THREADS: AtomicUsize = AtomicUsize::new(0);

thread_local! {
    /// Set on threads that are already running items, so that a loop inside a loop does not multiply the threads.
    static BUSY: Cell<bool> = const { Cell::new(false) };
}

/// Sets how many threads the kernel may use. 1 turns threading off; 0 goes back to the default.
pub fn set_threads(n: usize) {
    THREADS.store(n, Ordering::Relaxed);
}

/// How many threads the kernel may use: the value given to [`set_threads`], else [`THREADS_VAR`], else every core.
pub fn threads() -> usize {
    static DEFAULT: OnceLock<usize> = OnceLock::new();
    match THREADS.load(Ordering::Relaxed) {
        0 => *DEFAULT.get_or_init(|| {
            std::env::var(THREADS_VAR)
                .ok()
                .and_then(|v| v.trim().parse().ok())
                .filter(|&n| n > 0)
                .unwrap_or_else(|| thread::available_parallelism().map_or(1, |n| n.get()))
        }),
        n => n,
    }
}

/// A loop that is still going after this long is worth more threads. Starting one costs some tens of microseconds.
const WORTH_MORE: Duration = Duration::from_micros(100);

/// Marks the thread as busy, and puts back what was there before even when an item panics.
struct Busy(bool);

impl Busy {
    fn enter() -> Self {
        Busy(BUSY.with(|b| b.replace(true)))
    }
}

impl Drop for Busy {
    fn drop(&mut self) {
        BUSY.with(|b| b.set(self.0));
    }
}

/// Calls `f(state, index, item)` for every item and returns the results in the order of the items.
///
/// The `state` holds caches that cannot be shared: the calling thread works with `own` and keeps it, every other thread
/// makes one with `init`. With `parallel` false, a single thread allowed, fewer than two items, or a call from inside
/// another `map_mut`, the items run one after another on the calling thread. A panic in `f` reaches the caller.
pub fn map_mut<T, S, R>(
    parallel: bool,
    items: &mut [T],
    own: &mut S,
    init: impl Fn() -> S + Sync,
    f: impl Fn(&mut S, usize, &mut T) -> R + Sync,
) -> Vec<R>
where
    T: Send,
    R: Send,
{
    let count = items.len();
    let workers = threads().min(count);
    if !parallel || workers < 2 || BUSY.with(Cell::get) {
        return items.iter_mut().enumerate().map(|(i, item)| f(own, i, item)).collect();
    }

    let team = Team {
        queue: Mutex::new(Queue { items: items.iter_mut().enumerate(), to_start: workers - 1 }),
        done: Mutex::new(Vec::with_capacity(count)),
        panic: Mutex::new(None),
        init,
        f,
    };
    thread::scope(|scope| {
        // One helper at once, so that a long first item holds nobody up; the others when the loop turns out to be long.
        team.start(scope, 1);
        team.work(scope, || own);
    });
    if let Some(panic) = lock(&team.panic).take() {
        resume_unwind(panic);
    }
    let mut done = std::mem::take(&mut *lock(&team.done));
    done.sort_unstable_by_key(|&(i, _)| i);
    done.into_iter().map(|(_, r)| r).collect()
}

fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

/// The items nobody has taken yet, and how many helpers may still be started.
struct Queue<'item, T> {
    items: Enumerate<IterMut<'item, T>>,
    to_start: usize,
}

/// What the threads of one loop share.
struct Team<'item, T, R, I, F> {
    queue: Mutex<Queue<'item, T>>,
    done: Mutex<Vec<(usize, R)>>,
    /// The first panic of a helper.
    panic: Mutex<Option<Box<dyn Any + Send>>>,
    init: I,
    f: F,
}

impl<T, S, R, I, F> Team<'_, T, R, I, F>
where
    T: Send,
    R: Send,
    I: Fn() -> S + Sync,
    F: Fn(&mut S, usize, &mut T) -> R + Sync,
{
    /// Starts up to `n` helpers, but no more than are allowed and not when no item is waiting.
    fn start<'scope>(&'scope self, scope: &'scope Scope<'scope, '_>, n: usize) {
        for _ in 0..n {
            {
                let mut queue = lock(&self.queue);
                if queue.to_start == 0 || queue.items.len() == 0 {
                    return;
                }
                queue.to_start -= 1;
            }
            let help = move || {
                let mut state = None;
                let work = || self.work(scope, || state.get_or_insert_with(&self.init));
                if let Err(panic) = catch_unwind(AssertUnwindSafe(work)) {
                    lock(&self.panic).get_or_insert(panic);
                }
            };
            // When the system refuses another thread, the ones already running do the work.
            if thread::Builder::new().spawn_scoped(scope, help).is_err() {
                return;
            }
        }
    }

    /// Takes items until none is left. `state` is asked for with the first one.
    fn work<'scope, 's>(&'scope self, scope: &'scope Scope<'scope, '_>, state: impl FnOnce() -> &'s mut S)
    where
        S: 's,
    {
        let _busy = Busy::enter();
        let started = Instant::now();
        let mut state = Err(state);
        let mut done = Vec::new();
        loop {
            let (item, more_help) = {
                let mut queue = lock(&self.queue);
                (queue.items.next(), queue.to_start > 0)
            };
            let Some((i, item)) = item else { break };
            if more_help && started.elapsed() > WORTH_MORE {
                self.start(scope, usize::MAX);
            }
            let s = match state {
                Ok(s) => s,
                Err(make) => make(),
            };
            done.push((i, (self.f)(s, i, item)));
            state = Ok(s);
        }
        lock(&self.done).append(&mut done);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;
    use std::time::Duration;

    /// The setting is global, so the tests that change it take turns.
    fn with_threads<R>(n: usize, f: impl FnOnce() -> R) -> R {
        static TURN: Mutex<()> = Mutex::new(());
        let _turn = TURN.lock().unwrap_or_else(PoisonError::into_inner);
        set_threads(n);
        let r = f();
        set_threads(0);
        r
    }

    #[test]
    fn results_keep_the_order_of_the_items() {
        for n in [1, 2, 3, 16] {
            for count in [0, 1, 2, 7, 1000] {
                let mut items: Vec<usize> = (0..count).collect();
                let out = with_threads(n, || {
                    map_mut(true, &mut items, &mut (), || (), |_, i, x| {
                        *x += 1;
                        (i, *x * 10)
                    })
                });
                assert_eq!(out, (0..count).map(|i| (i, (i + 1) * 10)).collect::<Vec<_>>());
                assert_eq!(items, (1..=count).collect::<Vec<_>>());
            }
        }
    }

    fn ids(parallel: bool, n: usize) -> HashSet<thread::ThreadId> {
        with_threads(n, || {
            map_mut(parallel, &mut [(); 40], &mut (), || (), |_, _, _| {
                thread::sleep(Duration::from_millis(2));
                thread::current().id()
            })
        })
        .into_iter()
        .collect()
    }

    #[test]
    fn the_setting_limits_the_threads() {
        assert_eq!(ids(true, 1).len(), 1);
        assert_eq!(ids(false, 8).len(), 1);
        let used = ids(true, 4).len();
        assert!((2..=4).contains(&used), "{used} threads");
    }

    #[test]
    fn a_loop_inside_a_loop_stays_on_its_thread() {
        let same = with_threads(4, || {
            map_mut(true, &mut [(); 8], &mut (), || (), |_, _, _| {
                let me = thread::current().id();
                map_mut(true, &mut [(); 8], &mut (), || (), |_, _, _| thread::current().id()).iter().all(|&t| t == me)
            })
        });
        assert!(same.into_iter().all(|s| s));
    }

    #[test]
    fn the_calling_thread_keeps_its_state() {
        for n in [1, 4] {
            let mut own = 100;
            let out = with_threads(n, || {
                map_mut(true, &mut [(); 40], &mut own, || 0, |state, _, _| {
                    thread::sleep(Duration::from_millis(1));
                    *state += 1;
                    *state
                })
            });
            let mine = out.iter().filter(|&&s| s > 100).count();
            assert_eq!(own, 100 + mine, "{n} threads");
            assert!(mine > 0 && (n > 1 || mine == 40), "{mine} items on the calling thread of {n}");
        }
    }

    #[test]
    fn a_panic_reaches_the_caller_and_the_next_loop_works() {
        with_threads(4, || {
            let r = catch_unwind(AssertUnwindSafe(|| {
                map_mut(true, &mut [0; 64], &mut (), || (), |_, i, _| assert_ne!(i, 20, "item 20"))
            }));
            assert!(r.is_err());
            assert!(!BUSY.with(Cell::get));
            assert_eq!(map_mut(true, &mut [1, 2, 3], &mut (), || (), |_, _, x| *x * 2), [2, 4, 6]);
        });
    }
}
