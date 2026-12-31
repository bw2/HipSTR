//! How often PCR adds or removes bases of a repeat.

use std::collections::BTreeMap;
use std::fmt;

use crate::error::die;
use crate::math::ln;
use crate::number_format::general;
use crate::text_scanner::Scanner;

/// The probability that PCR makes a repeat longer or shorter, and how the size of the change is distributed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StutterChanges {
    /// The parameter of the geometric distribution of sizes
    pub geom: f64,
    pub up: f64,
    pub down: f64,
}

#[derive(Clone, Copy)]
struct LogChanges {
    no_step: f64,
    step: f64,
    up: f64,
    down: f64,
}

impl LogChanges {
    fn new(changes: &StutterChanges) -> Self {
        LogChanges {
            no_step: ln(changes.geom),
            step: ln(1.0 - changes.geom),
            up: ln(changes.up),
            down: ln(changes.down),
        }
    }

    /// The log-probability of a certain change that isn't 0.
    fn log_pmf(&self, change: i32) -> f64 {
        let direction = if change < 0 { self.down } else { self.up };
        direction + self.no_step + self.step * (change.abs() - 1) as f64
    }
}

#[derive(Clone)]
pub struct StutterModel {
    /// Changes by whole repeat units, with sizes in units
    pub in_frame: StutterChanges,
    /// Other changes, with sizes in bp
    pub out_of_frame: StutterChanges,
    pub period: i32,
    log_in_frame: LogChanges,
    log_out_of_frame: LogChanges,
    log_equal: f64,
}

impl StutterModel {
    pub fn new(in_frame: StutterChanges, out_of_frame: StutterChanges, period: i32) -> Self {
        for changes in [&in_frame, &out_of_frame] {
            assert!(changes.geom > 0.0 && changes.geom < 1.0 && changes.up > 0.0 && changes.down > 0.0);
        }
        assert!(in_frame.up + in_frame.down + out_of_frame.up + out_of_frame.down < 1.0);
        assert!(period > 0 && period < 10);
        StutterModel {
            in_frame,
            out_of_frame,
            period,
            log_in_frame: LogChanges::new(&in_frame),
            log_out_of_frame: LogChanges::new(&out_of_frame),
            log_equal: ln(1.0 - in_frame.up - in_frame.down - out_of_frame.up - out_of_frame.down),
        }
    }

    /// The model of `--def-stutter-model`.
    pub fn default_for_period(period: i32) -> Self {
        StutterModel::new(
            StutterChanges { geom: 0.95, up: 0.05, down: 0.05 },
            StutterChanges { geom: 0.95, up: 0.01, down: 0.01 },
            period,
        )
    }

    /// The log-probability that PCR changes the length of a repeat by the given number of bases.
    pub fn log_stutter_pmf(&self, bp_change: i32) -> f64 {
        let units = bp_change / self.period;
        let log_pmf = if bp_change % self.period != 0 {
            // Counts the sizes that aren't multiples of the period
            self.log_out_of_frame.log_pmf(bp_change - units)
        } else if units == 0 {
            self.log_equal
        } else {
            self.log_in_frame.log_pmf(units)
        };
        assert!(log_pmf <= 0.0);
        log_pmf
    }

    pub fn is_close_to(&self, other: &StutterModel, max_difference: f64) -> bool {
        let is_close = |a: &StutterChanges, b: &StutterChanges| {
            (b.geom - a.geom).abs() < max_difference
                && (b.up - a.up).abs() < max_difference
                && (b.down - a.down).abs() < max_difference
        };
        is_close(&self.in_frame, &other.in_frame) && is_close(&self.out_of_frame, &other.out_of_frame)
    }

    /// The columns of a stutter model file that follow the position.
    pub fn to_file_columns(&self) -> String {
        let columns = |changes: &StutterChanges| {
            format!("{}\t{}\t{}", general(changes.geom), general(changes.down), general(changes.up))
        };
        format!("{}\t{}\t{}", columns(&self.in_frame), columns(&self.out_of_frame), self.period)
    }
}

impl fmt::Display for StutterModel {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let parameters = |size: &str, changes: &StutterChanges| {
            let StutterChanges { geom, up, down } = *changes;
            format!("[{size}={}, P_DOWN={}, P_UP={}]", general(geom), general(down), general(up))
        };
        writeln!(f, "\n\tIN_FRAME {}", parameters("P_GEOM(rep)", &self.in_frame))?;
        writeln!(f, "\tOUT_FRAME{}", parameters("P_GEOM(bp) ", &self.out_of_frame))
    }
}

/// Stutter models by chromosome, start and stop.
pub type StutterModels = BTreeMap<(String, i32, i32), StutterModel>;

/// Reads a file with the columns CHROM START STOP and the parameters of the model of each locus.
pub fn read_stutter_models(path: &str) -> StutterModels {
    let bytes = std::fs::read(path)
        .unwrap_or_else(|_| die(&format!("Failed to open input file for stutter models. Filename = {path}")));
    let text = String::from_utf8_lossy(&bytes);
    let mut models = BTreeMap::new();
    let mut scanner = Scanner(&text);
    while let Some(key) = (|| Some((scanner.word()?.to_string(), scanner.int()?, scanner.int()?)))() {
        let (line, rest) = scanner.0.split_once('\n').unwrap_or((scanner.0, ""));
        scanner = Scanner(rest);
        let mut line = Scanner(line);
        let mut changes = || {
            let (geom, down, up) = (line.float()?, line.float()?, line.float()?);
            Some(StutterChanges { geom, up, down })
        };
        let parameters = (|| Some((changes()?, changes()?)))().zip(line.int());
        let Some(((in_frame, out_of_frame), period)) = parameters else {
            die("Improperly formatted stutter model file")
        };
        if period < 1 {
            die("Improperly formatted stutter model file. One or more entries have a motif length < 1");
        }
        if period > 9 {
            die("Improperly formatted stutter model file. One or more entries have a motif length > 9");
        }
        models.entry(key).or_insert_with(|| StutterModel::new(in_frame, out_of_frame, period));
    }
    models
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sizes_out_of_frame_skip_multiples_of_the_period() {
        let model = StutterModel::default_for_period(3);
        let out_of_frame = |rank: i32| ln(0.01) + ln(0.95) + ln(1.0 - 0.95) * (rank - 1) as f64;
        assert_eq!(model.log_stutter_pmf(1), out_of_frame(1));
        assert_eq!(model.log_stutter_pmf(2), out_of_frame(2));
        assert_eq!(model.log_stutter_pmf(4), out_of_frame(3));
        assert_eq!(model.log_stutter_pmf(-5), out_of_frame(4));
        assert_eq!(model.log_stutter_pmf(-6), ln(0.05) + ln(0.95) + ln(1.0 - 0.95));
        assert_eq!(model.log_stutter_pmf(0), ln(1.0 - 0.05 - 0.05 - 0.01 - 0.01));
    }

    #[test]
    fn display_lists_both_kinds_of_changes() {
        assert_eq!(
            StutterModel::default_for_period(2).to_string(),
            "\n\tIN_FRAME [P_GEOM(rep)=0.95, P_DOWN=0.05, P_UP=0.05]\n\tOUT_FRAME[P_GEOM(bp) =0.95, P_DOWN=0.01, P_UP=0.01]\n"
        );
    }
}
