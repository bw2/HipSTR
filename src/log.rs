//! Log messages.

use std::fmt;

/// How much to log.
#[derive(Clone, Copy, PartialEq)]
pub enum Verbosity {
    Full,
    /// Leave out the details of each locus
    Quiet,
    Silent,
}

/// Collects log messages until they are written.
pub struct Log {
    pub text: String,
    pub verbosity: Verbosity,
}

impl Log {
    pub fn new(verbosity: Verbosity) -> Self {
        Log { text: String::new(), verbosity }
    }

    /// Logs a message unless the log is silent.
    pub fn full(&mut self, message: fmt::Arguments) {
        if self.verbosity != Verbosity::Silent {
            let _ = fmt::write(&mut self.text, message);
        }
    }

    /// Logs a message about the details of a locus.
    pub fn selective(&mut self, message: fmt::Arguments) {
        if self.verbosity == Verbosity::Full {
            let _ = fmt::write(&mut self.text, message);
        }
    }
}
