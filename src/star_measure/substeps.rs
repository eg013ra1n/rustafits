//! The calling thread's CPU time, for debug timers (Plan A Task 13b). Pool queueing inflates a phase's wall 1.2-5.8x, so
//! thread CPU is the ranking signal. Timers only: no number, `.athf`, `metrics` or `.athm` byte depends on it.
//!
//! **Thread CPU** is `CLOCK_THREAD_CPUTIME_ID` (Unix; 0 elsewhere).

#[cfg(unix)]
use std::sync::Once;

/// The calling thread's CPU time in ns (0 where the platform has no per-thread clock).
#[cfg(unix)]
pub fn thread_cpu_ns() -> u64 {
    let mut ts = libc::timespec {
        tv_sec: 0,
        tv_nsec: 0,
    };
    // SAFETY: `ts` is a valid out-pointer; the clock id is a constant the platform defines.
    let rc = unsafe { libc::clock_gettime(libc::CLOCK_THREAD_CPUTIME_ID, &mut ts) };
    if rc != 0 {
        static WARN: Once = Once::new();
        WARN.call_once(|| {
            tracing::warn!(
                error = %std::io::Error::last_os_error(),
                "the thread CPU clock failed; sub-step CPU timings read 0 from here on"
            );
        });
        return 0;
    }
    (ts.tv_sec as u64) * 1_000_000_000 + ts.tv_nsec as u64
}

#[cfg(not(unix))]
pub fn thread_cpu_ns() -> u64 {
    0
}
