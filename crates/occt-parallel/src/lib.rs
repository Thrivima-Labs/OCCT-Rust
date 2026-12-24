//! The core-count setting and the parallel loops shared by the kernel crates.
//!
//! This stands where OCCT has `OSD_Parallel`, `OSD_ThreadPool` and `BOPTools_Parallel`. It uses only `std`.
//!
//! [`map_mut`] returns its results in the order of the items, whatever the number of threads, so an algorithm whose
//! items do not depend on each other gives the same answer on one core and on all of them.
//!
//! Loops may be nested: [`map_inside`] is for a loop inside one long item of another loop. All loops of the program
//! share the cores, so a core that runs out of items in one loop is free to help with another.

use std::any::Any;
use std::cell::Cell;
use std::iter::Enumerate;
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
use std::slice::IterMut;
use std::sync::atomic::{AtomicUsize, Ordering::SeqCst};
use std::sync::{Condvar, Mutex, MutexGuard, OnceLock, PoisonError};
use std::thread::{self, Scope};
use std::time::{Duration, Instant};

/// The environment variable that sets the number of threads when the program does not.
pub const THREADS_VAR: &str = "OCCT_THREADS";

/// 0 means "not set": use the environment variable, else every core.
static THREADS: AtomicUsize = AtomicUsize::new(0);

/// Sets how many threads the kernel may use. 1 turns threading off; 0 goes back to the default.
pub fn set_threads(n: usize) {
    THREADS.store(n, SeqCst);
    wake_helpers();
}

/// How many threads the kernel may use: the value given to [`set_threads`], else [`THREADS_VAR`], else every core.
///
/// Always 1 in WebAssembly for the browser (`wasm32-unknown-unknown`): `std` has neither threads nor a clock there, and a
/// loop on several threads needs both.
pub fn threads() -> usize {
    static DEFAULT: OnceLock<usize> = OnceLock::new();
    if cfg!(all(target_family = "wasm", target_os = "unknown")) {
        return 1;
    }
    match THREADS.load(SeqCst) {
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

/// What a helper usually needs to get going.
const USUAL_DELAY: Duration = Duration::from_micros(50);

/// What the last helpers needed to get going, on average, and when the last one did.
static DELAY: Mutex<Option<(Duration, Instant)>> = Mutex::new(None);

/// How long a loop has to last before it gets helpers: as long as a helper needs to get going. A loop cannot end before
/// all its helpers have had their turn, so a short one is done sooner without any.
///
/// While other programs keep the cores busy, some helpers need milliseconds. The last ones have shown that, but it counts
/// only for fifty times as long, so that short loops get helpers again when the cores are free. A loop that lasts half a
/// millisecond gets them in any case.
fn patience() -> Duration {
    recent(*lock(&DELAY)).map_or(USUAL_DELAY, |delay| delay.clamp(USUAL_DELAY, 10 * USUAL_DELAY))
}

/// A helper has got going, this long after it was started. One that was late does not decide alone.
fn note_delay(delay: Duration) {
    let mut last = lock(&DELAY);
    let mean = recent(*last).map_or(delay, |before| (7 * before + delay) / 8);
    *last = Some((mean, Instant::now()));
}

fn recent(last: Option<(Duration, Instant)>) -> Option<Duration> {
    last.filter(|(delay, at)| at.elapsed() < 50 * *delay).map(|(delay, _)| delay)
}

/// How many threads are running items, in all loops of the program together.
static RUNNING: AtomicUsize = AtomicUsize::new(0);

/// Where helpers wait for a core. Signalled when a core gets free, also by a higher setting, and when a loop has no item
/// left to wait for.
static WAITING: (Mutex<()>, Condvar) = (Mutex::new(()), Condvar::new());

thread_local! {
    /// Set while the thread is running items: may a loop inside them use more threads?
    static INSIDE: Cell<Option<bool>> = const { Cell::new(None) };
}

/// Notes that the thread is running items, and puts back what was there before even when an item panics.
struct Inside(Option<bool>);

impl Inside {
    fn enter(parallel: bool) -> Self {
        Inside(INSIDE.with(|i| i.replace(Some(parallel))))
    }
}

impl Drop for Inside {
    fn drop(&mut self) {
        INSIDE.with(|i| i.set(self.0));
    }
}

/// A core that a thread is running items on.
struct Core;

impl Core {
    /// For the thread that starts a loop: it runs anyway, whether or not a core is free.
    fn count() -> Self {
        RUNNING.fetch_add(1, SeqCst);
        Core
    }
    /// For a helper: only when a core is free.
    fn take() -> Option<Self> {
        let mut running = RUNNING.load(SeqCst);
        while running < threads() {
            match RUNNING.compare_exchange(running, running + 1, SeqCst, SeqCst) {
                Ok(_) => return Some(Core),
                Err(now) => running = now,
            }
        }
        None
    }
    /// Waits until a core is free, but only as long as `needed`.
    fn wait(needed: impl Fn() -> bool) -> Option<Self> {
        let mut guard = lock(&WAITING.0);
        loop {
            if !needed() {
                return None;
            }
            if let Some(core) = Core::take() {
                return Some(core);
            }
            guard = WAITING.1.wait(guard).unwrap_or_else(PoisonError::into_inner);
        }
    }
}

impl Drop for Core {
    fn drop(&mut self) {
        RUNNING.fetch_sub(1, SeqCst);
        wake_helpers();
    }
}

fn free_cores() -> usize {
    threads().saturating_sub(RUNNING.load(SeqCst))
}

fn wake_helpers() {
    let _guard = lock(&WAITING.0);
    WAITING.1.notify_all();
}

/// Calls `f(state, index, item)` for every item and returns the results in the order of the items.
///
/// The `state` holds caches that cannot be shared: the calling thread works with `own` and keeps it, every other thread
/// makes one with `init`. With `parallel` false, a single thread allowed or fewer than two items, the items run one
/// after another on the calling thread. A panic in `f` reaches the caller; items that have not started by then are left
/// out.
///
/// `long` says that an item may take a millisecond or more. Then a helper is started at once, so that a long item holds
/// nobody up. Else helpers come only when the loop has lasted 0.05 ms, or up to 0.5 ms while they are slow to get going
/// because the computer is busy: many loops are done by then.
pub fn map_mut<T, S, R>(
    parallel: bool,
    long: bool,
    items: &mut [T],
    own: &mut S,
    init: impl Fn() -> S + Sync,
    f: impl Fn(&mut S, usize, &mut T) -> R + Sync,
) -> Vec<R>
where
    T: Send,
    R: Send,
{
    run(parallel, long, items, own, init, f)
}

/// [`map_mut`] for a loop inside an item of another loop, in code that has no parallel option of its own: it runs in
/// parallel when the loop around it does, on the cores that are idle at the time.
///
/// While the calling thread waits for its helpers, others may use its core. It has one again as soon as the last helper is
/// done, so it may hold a lock during the loop, as long as the items of the loop do not need that lock.
pub fn map_inside<T, S, R>(
    long: bool,
    items: &mut [T],
    own: &mut S,
    init: impl Fn() -> S + Sync,
    f: impl Fn(&mut S, usize, &mut T) -> R + Sync,
) -> Vec<R>
where
    T: Send,
    R: Send,
{
    run(may_split(), long, items, own, init, f)
}

/// Is this code running inside an item of a parallel loop, so that [`map_inside`] may use more threads?
pub fn may_split() -> bool {
    INSIDE.with(Cell::get) == Some(true)
}

fn run<T, S, R>(
    parallel: bool,
    helper_at_once: bool,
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
    let parallel = parallel && threads() > 1;
    // A thread that is running items of another loop has been counted there.
    let nested = INSIDE.with(Cell::get).is_some();
    let mut core = (!nested).then(Core::count);
    let _inside = Inside::enter(parallel);
    if !parallel || count < 2 {
        return items.iter_mut().enumerate().map(|(i, item)| f(own, i, item)).collect();
    }

    let team = Team {
        queue: Mutex::new(Queue { items: items.iter_mut().enumerate(), coming: 0, working: 0, lent: false }),
        done: Mutex::new(Vec::with_capacity(count)),
        panic: Mutex::new(None),
        started: Instant::now(),
        patience: patience(),
        helper_at_once,
        init,
        f,
    };
    thread::scope(|scope| {
        if helper_at_once {
            team.start(scope);
        }
        team.guarded(|| team.work(scope, || own));
        // While this thread only waits for its helpers, others may use its core.
        core = None;
        if nested {
            team.lend();
        }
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

/// The items nobody has taken yet and the helpers.
struct Queue<'item, T> {
    items: Enumerate<IterMut<'item, T>>,
    /// Helpers that have been started but have no core yet.
    coming: usize,
    /// Helpers that have a core.
    working: usize,
    /// Does the calling thread get the core of the last helper that is working?
    lent: bool,
}

/// What the threads of one loop share.
struct Team<'item, T, R, I, F> {
    queue: Mutex<Queue<'item, T>>,
    done: Mutex<Vec<(usize, R)>>,
    /// The first panic of an item.
    panic: Mutex<Option<Box<dyn Any + Send>>>,
    started: Instant,
    /// After this long, helpers are started for all free cores.
    patience: Duration,
    /// Always have one helper on its way, so that long items hold nobody up.
    helper_at_once: bool,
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
    /// Starts a helper if more items wait than helpers are on their way.
    fn start<'scope>(&'scope self, scope: &'scope Scope<'scope, '_>) {
        {
            let mut queue = lock(&self.queue);
            if queue.items.len() <= queue.coming {
                return;
            }
            queue.coming += 1;
        }
        let asked = Instant::now();
        let help = move || {
            note_delay(asked.elapsed());
            self.help(scope);
        };
        // When the system refuses another thread, the ones already running do the work.
        if thread::Builder::new().spawn_scoped(scope, help).is_err() {
            lock(&self.queue).coming -= 1;
        }
    }

    /// Keeps the first panic for the caller. Nobody needs the items that are left then, so they are dropped: a helper
    /// that still waits for a core to run them on would hold up the end of the loop.
    fn guarded(&self, work: impl FnOnce()) {
        if let Err(panic) = catch_unwind(AssertUnwindSafe(work)) {
            lock(&self.panic).get_or_insert(panic);
            lock(&self.queue).items = [].iter_mut().enumerate();
            wake_helpers();
        }
    }

    /// What a helper does: waits for a core, then takes items until none is left.
    fn help<'scope>(&'scope self, scope: &'scope Scope<'scope, '_>) {
        // With no item left there is nothing to wait for.
        let core = Core::wait(|| lock(&self.queue).items.len() > 0);
        {
            let mut queue = lock(&self.queue);
            queue.coming -= 1;
            queue.working += core.is_some() as usize;
        }
        let Some(core) = core else { return };
        self.guarded(|| {
            let mut state = None;
            self.work(scope, || state.get_or_insert_with(&self.init));
        });
        self.leave(core);
    }

    /// The end of a helper that had a core: the last one hands it to the calling thread if that has lent its own.
    fn leave(&self, core: Core) {
        let to_caller = {
            let mut queue = lock(&self.queue);
            queue.working -= 1;
            // Only once: a helper that got its core just before the last item was taken may still come after this one.
            queue.working == 0 && std::mem::take(&mut queue.lent)
        };
        if to_caller {
            std::mem::forget(core);
        }
    }

    /// For the calling thread of a loop inside another one, when no item is left: others may use its core while its
    /// helpers are still at work. It does not wait for a free one afterwards, the last helper hands over its own. So
    /// every item in progress keeps a core, and there are never more of them than cores.
    fn lend(&self) {
        let mut queue = lock(&self.queue);
        if queue.working > 0 {
            queue.lent = true;
            drop(queue);
            drop(Core);
        }
    }

    /// Takes items until none is left. `state` is asked for with the first one.
    fn work<'scope, 's>(&'scope self, scope: &'scope Scope<'scope, '_>, state: impl FnOnce() -> &'s mut S)
    where
        S: 's,
    {
        let _inside = Inside::enter(true);
        let mut state = Err(state);
        let mut done = Vec::new();
        loop {
            let (item, waiting, coming) = {
                let mut queue = lock(&self.queue);
                (queue.items.next(), queue.items.len(), queue.coming)
            };
            let Some((i, item)) = item else { break };
            if waiting == 0 {
                if coming > 0 {
                    wake_helpers();
                }
            } else {
                // This item may last, and those of the other threads too: then nobody comes by here to start a helper for
                // the items that wait. So the next one is always on its way, and more of them once the loop has lasted.
                // Every thread starts only one before it goes on with its item: to start them all takes longer than many
                // a loop.
                let ready = self.helper_at_once as usize;
                let wanted = if self.started.elapsed() > self.patience { free_cores().max(ready) } else { ready };
                if coming < wanted {
                    self.start(scope);
                }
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

    /// The setting is global, so the tests that change it or look at the cores take turns.
    fn with_threads<R>(n: usize, f: impl FnOnce() -> R) -> R {
        static TURN: Mutex<()> = Mutex::new(());
        let _turn = TURN.lock().unwrap_or_else(PoisonError::into_inner);
        set_threads(n);
        let r = f();
        set_threads(0);
        assert_eq!(RUNNING.load(SeqCst), 0, "a core was not given back");
        assert_eq!(INSIDE.with(Cell::get), None);
        r
    }

    /// A count that threads can wait for, so that no test depends on how fast a busy computer is.
    #[derive(Default)]
    struct Count(Mutex<usize>, Condvar);

    impl Count {
        fn add(&self) -> usize {
            let mut n = lock(&self.0);
            *n += 1;
            self.1.notify_all();
            *n
        }
        /// Waits until the count is `goal`. After a minute it will not come any more.
        fn reach(&self, goal: usize) {
            let wait = self.1.wait_timeout_while(lock(&self.0), Duration::from_secs(60), |n| *n < goal);
            let (n, _) = wait.unwrap_or_else(PoisonError::into_inner);
            assert!(*n >= goal, "{n} after a minute, not {goal}");
        }
        /// Lets items go on in groups of `n`. An item keeps its thread, so this takes `n` threads at the same time.
        fn meet(&self, n: usize) {
            self.reach(self.add().div_ceil(n) * n);
        }
    }

    /// Without a helper from the start, all come as soon as the loop has lasted.
    #[test]
    fn a_loop_of_short_items_gets_help_when_it_lasts() {
        with_threads(4, || {
            let all = Count::default();
            map_mut(true, false, &mut [(); 9], &mut (), || (), |_, i, _| match i {
                0 => thread::sleep(20 * USUAL_DELAY),
                _ => all.meet(4),
            });
        });
    }

    /// A helper that was late makes the next loops wait longer before they start one, but not for good.
    #[test]
    fn a_late_helper_is_remembered_for_a_while() {
        with_threads(4, || {
            let late = Duration::from_millis(2);
            let begun = Instant::now();
            *lock(&DELAY) = Some((late, begun));
            let wait = patience();
            let mut threads = [thread::current().id(); 40];
            map_mut(true, false, &mut threads, &mut (), || (), |_, _, id| *id = thread::current().id());
            if begun.elapsed() < 10 * USUAL_DELAY {
                assert_eq!(wait, 10 * USUAL_DELAY);
                assert_eq!(threads, [thread::current().id(); 40], "a helper came to a loop that was done sooner");
            }
            *lock(&DELAY) = Some((late, Instant::now()));
            thread::sleep(51 * late);
            assert_eq!(patience(), USUAL_DELAY);
        });
    }

    /// Counts how many threads are inside at the same time.
    #[derive(Default)]
    struct Meter {
        now: AtomicUsize,
        most: AtomicUsize,
    }

    impl Meter {
        fn during(&self, ms: u64) {
            let n = self.now.fetch_add(1, SeqCst) + 1;
            self.most.fetch_max(n, SeqCst);
            thread::sleep(Duration::from_millis(ms));
            self.now.fetch_sub(1, SeqCst);
        }
        fn most(&self) -> usize {
            self.most.load(SeqCst)
        }
    }

    #[test]
    fn results_keep_the_order_of_the_items() {
        for n in [1, 2, 3, 16] {
            for count in [0, 1, 2, 7, 1000] {
                let mut items: Vec<usize> = (0..count).collect();
                let out = with_threads(n, || {
                    map_mut(true, true, &mut items, &mut (), || (), |_, i, x| {
                        *x += 1;
                        (i, *x * 10)
                    })
                });
                assert_eq!(out, (0..count).map(|i| (i, (i + 1) * 10)).collect::<Vec<_>>());
                assert_eq!(items, (1..=count).collect::<Vec<_>>());
            }
        }
    }

    #[test]
    fn the_setting_limits_the_threads() {
        for (parallel, n, used) in [(true, 1, 1), (false, 8, 1), (true, 4, 4)] {
            let together = Count::default();
            let ids = with_threads(n, || {
                map_mut(parallel, true, &mut [(); 40], &mut (), || (), |_, _, _| {
                    together.meet(used);
                    thread::current().id()
                })
            });
            assert_eq!(ids.into_iter().collect::<HashSet<_>>().len(), used);
        }
    }

    #[test]
    fn few_long_items_get_a_core_each() {
        // No item ends before all have started. So nobody may wait for the end of one before starting another thread.
        for n in [2, 3, 4, 8, 3, 4, 8] {
            let (one, inside) = (Count::default(), Count::default());
            with_threads(n, || {
                map_mut(true, true, &mut vec![(); n], &mut (), || (), |_, _, _| one.meet(n));
                map_mut(true, true, &mut [()], &mut (), || (), |_, _, _| {
                    map_inside(true, &mut vec![(); n], &mut (), || (), |_, _, _| inside.meet(n));
                });
            });
        }
    }

    /// Two levels of loops: `outer` items, each with a loop of `inner` items of `ms` milliseconds.
    fn nested(parallel: bool, outer: &[usize], ms: u64, meter: &Meter) -> Vec<Vec<usize>> {
        map_mut(parallel, true, &mut outer.to_vec(), &mut (), || (), |_, _, inner| {
            map_inside(true, &mut vec![(); *inner], &mut (), || (), |_, i, _| {
                meter.during(ms);
                i
            })
        })
    }

    #[test]
    fn loops_inside_loops_share_the_cores() {
        for long in [false, true] {
            // One long item among short ones: the cores that are done with those help inside it. Its items take a
            // millisecond until four threads have been there at once, and no time from then on.
            let meter = Meter::default();
            let out = with_threads(4, || {
                map_mut(true, true, &mut [1, 1, 60_000, 1, 1], &mut (), || (), |_, _, inner| {
                    map_inside(long, &mut vec![(); *inner], &mut (), || (), |_, i, _| {
                        if *inner > 1 && meter.most() < 4 {
                            meter.during(1);
                        }
                        i
                    })
                })
            });
            assert_eq!(out[2], (0..60_000).collect::<Vec<_>>());
            assert_eq!(meter.most(), 4, "threads at once");
        }
        // Never more threads than allowed, even when every item has a loop inside.
        let meter = Meter::default();
        with_threads(3, || nested(true, &[20; 6], 1, &meter));
        assert!(meter.most() <= 3, "{} threads at once", meter.most());
    }

    #[test]
    fn a_loop_inside_a_single_item_uses_the_cores() {
        let together = Count::default();
        with_threads(4, || {
            map_mut(true, true, &mut [()], &mut (), || (), |_, _, _| {
                map_inside(true, &mut [(); 24], &mut (), || (), |_, _, _| together.meet(4));
            });
        });
    }

    #[test]
    fn a_loop_inside_goes_along_with_the_one_around_it() {
        let meter = Meter::default();
        with_threads(4, || nested(false, &[8, 8], 1, &meter));
        assert_eq!(meter.most(), 1, "the outer loop was not to be parallel");
        with_threads(4, || map_inside(true, &mut [(); 8], &mut (), || (), |_, _, _| meter.during(1)));
        assert_eq!(meter.most(), 1, "there is no outer loop");
        with_threads(4, || assert!(!may_split()));
    }

    #[test]
    fn a_long_first_item_holds_nobody_up() {
        // The first item of the inner loop starts while all cores are busy, and ends only after the other items.
        let (busy, started, done) = (Count::default(), Count::default(), Count::default());
        with_threads(2, || {
            map_mut(true, true, &mut [0, 1], &mut (), || (), |_, _, outer| {
                if *outer == 1 {
                    busy.add();
                    started.reach(1);
                    return;
                }
                busy.reach(1);
                map_inside(true, &mut [(); 3], &mut (), || (), |_, i, _| {
                    if i == 0 {
                        started.add();
                        done.reach(2);
                    } else {
                        done.add();
                    }
                });
            })
        });
    }

    #[test]
    fn no_more_items_in_progress_than_cores() {
        // Every item has a loop inside and lends its core while the helpers of that loop are still at work.
        let (now, most) = (AtomicUsize::new(0), AtomicUsize::new(0));
        with_threads(4, || {
            map_mut(true, true, &mut [(); 300], &mut (), || (), |_, _, _| {
                most.fetch_max(now.fetch_add(1, SeqCst) + 1, SeqCst);
                map_mut(true, true, &mut [(); 3], &mut (), || (), |_, _, _| thread::sleep(Duration::from_micros(50)));
                now.fetch_sub(1, SeqCst);
            })
        });
        assert!(most.load(SeqCst) <= 4, "{} items at once", most.load(SeqCst));
    }

    #[test]
    fn a_lent_core_comes_back_whatever_others_do() {
        // While the core is lent, two more threads of the program start loops, which end only after this one.
        let (inside, others, end) = (Count::default(), Count::default(), Count::default());
        with_threads(2, || {
            thread::scope(|scope| {
                for _ in 0..2 {
                    scope.spawn(|| {
                        inside.reach(2);
                        map_mut(true, true, &mut [()], &mut (), || (), |_, _, _| {
                            others.add();
                            end.reach(1);
                        });
                    });
                }
                map_mut(true, true, &mut [()], &mut (), || (), |_, _, _| {
                    let caller = thread::current().id();
                    map_inside(true, &mut [(); 2], &mut (), || (), |_, _, _| {
                        inside.meet(2);
                        others.reach(2);
                        // The helper goes on until the calling thread has lent its core.
                        let from = Instant::now();
                        while thread::current().id() != caller && RUNNING.load(SeqCst) > 3 {
                            assert!(from.elapsed() < Duration::from_secs(60), "the core is not lent");
                            thread::yield_now();
                        }
                    });
                    end.add();
                });
            });
        });
    }

    #[test]
    fn a_lent_core_is_handed_over_only_once() {
        with_threads(4, || {
            let team = Team {
                queue: Mutex::new(Queue { items: [].iter_mut().enumerate(), coming: 0, working: 1, lent: false }),
                done: Mutex::new(Vec::new()),
                panic: Mutex::new(None),
                started: Instant::now(),
                patience: USUAL_DELAY,
                helper_at_once: true,
                init: || (),
                f: |_: &mut (), _: usize, _: &mut ()| (),
            };
            let [caller, first, late] = [(); 3].map(|_| Core::count());
            // The calling thread lends its core, the helper at work gives it one back.
            std::mem::forget(caller);
            team.lend();
            team.leave(first);
            assert_eq!(RUNNING.load(SeqCst), 2);
            // Then another one comes in that got its core while there was an item left.
            lock(&team.queue).working += 1;
            team.leave(late);
            assert_eq!(RUNNING.load(SeqCst), 1);
            drop(Core);
        });
    }

    #[test]
    fn items_may_wait_for_one_with_a_loop_inside() {
        // As for a lock that it holds. They may have all cores by the time it wants to go on, except the one of its helper.
        for _ in 0..200 {
            let end = Count::default();
            with_threads(3, || {
                map_mut(true, true, &mut [(); 8], &mut (), || (), |_, i, _| {
                    if i > 0 {
                        return end.reach(1);
                    }
                    map_inside(true, &mut [(); 4], &mut (), || (), |_, _, _| thread::sleep(Duration::from_micros(50)));
                    end.add();
                })
            });
        }
    }

    #[test]
    fn the_calling_thread_keeps_its_state() {
        for n in [1, 4] {
            let (mut own, together) = (100, Count::default());
            let out = with_threads(n, || {
                map_mut(true, true, &mut [(); 40], &mut own, || 0, |state, _, _| {
                    together.meet(n);
                    *state += 1;
                    *state
                })
            });
            let mine = out.iter().filter(|&&s| s > 100).count();
            assert_eq!((own, mine), (100 + 40 / n, 40 / n), "{n} threads");
        }
    }

    #[test]
    fn a_panic_reaches_the_caller_and_the_next_loop_works() {
        with_threads(4, || {
            for inside in [false, true] {
                let r = catch_unwind(AssertUnwindSafe(|| {
                    map_mut(true, true, &mut [0; 64], &mut (), || (), |_, i, _| {
                        if inside {
                            map_inside(true, &mut [0; 8], &mut (), || (), |_, j, _| assert_ne!((i, j), (20, 5), "item 20"));
                        } else {
                            assert_ne!(i, 20, "item 20");
                        }
                    })
                }));
                assert!(r.is_err());
                assert_eq!(map_mut(true, true, &mut [1, 2, 3], &mut (), || (), |_, _, x| *x * 2), [2, 4, 6]);
            }
        });
    }

    #[test]
    fn panics_on_every_core_at_once_hold_nobody_up() {
        // Both threads panic in an inner loop whose other items still wait for a helper, and the helper for a core.
        let both = std::sync::Barrier::new(2);
        with_threads(2, || {
            let r = catch_unwind(AssertUnwindSafe(|| {
                map_mut(true, true, &mut [(); 2], &mut (), || (), |_, _, _| {
                    map_inside(true, &mut [(); 4], &mut (), || (), |_, j, _| {
                        if j == 0 {
                            both.wait();
                            panic!("first item");
                        }
                    })
                })
            }));
            assert_eq!(r.unwrap_err().downcast_ref(), Some(&"first item"));
        });
    }

    #[test]
    fn many_small_loops_from_many_threads() {
        // Loops of all sizes start and end on several threads of the program at once; nothing may hang or get lost.
        with_threads(3, || {
            thread::scope(|scope| {
                for t in 0..4 {
                    scope.spawn(move || {
                        for k in 0..400usize {
                            let mut items: Vec<usize> = (0..(k + t) % 9).collect();
                            let out = map_mut(true, true, &mut items, &mut (), || (), |_, i, _| {
                                map_inside(k % 2 == 0, &mut [1usize; 5], &mut (), || (), |_, j, x| {
                                    if (i + j + k) % 50 == 0 {
                                        thread::sleep(Duration::from_micros(150));
                                    }
                                    *x
                                })
                                .len()
                            });
                            assert_eq!(out, vec![5; (k + t) % 9]);
                        }
                    });
                }
            });
        });
    }
}
