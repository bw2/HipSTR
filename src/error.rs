//! Reporting of errors that end the program.

/// Prints an error message and exits.
pub fn die(message: &str) -> ! {
    eprintln!("ERROR: {message}\nExiting...");
    std::process::exit(1);
}
