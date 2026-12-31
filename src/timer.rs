//! Measures CPU time.

/// Measures the CPU time of the current thread.
pub struct Timer(f64);

fn cpu_seconds(clock: libc::clockid_t) -> f64 {
    let mut time = libc::timespec { tv_sec: 0, tv_nsec: 0 };
    // SAFETY: the pointer is valid for writes
    unsafe { libc::clock_gettime(clock, &mut time) };
    time.tv_sec as f64 + time.tv_nsec as f64 / 1e9
}

/// The CPU time of all threads since the start of the program.
pub fn total_cpu_seconds() -> f64 {
    cpu_seconds(libc::CLOCK_PROCESS_CPUTIME_ID)
}

impl Timer {
    pub fn start() -> Self {
        Timer(cpu_seconds(libc::CLOCK_THREAD_CPUTIME_ID))
    }

    pub fn seconds(&self) -> f64 {
        cpu_seconds(libc::CLOCK_THREAD_CPUTIME_ID) - self.0
    }
}
