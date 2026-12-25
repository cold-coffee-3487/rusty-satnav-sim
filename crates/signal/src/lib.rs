//! GPS L1 C/A code generation and simplified baseband signal synthesis.
//!
//! This is not yet a full signal simulator: no front-end filter, quantization,
//! AGC, navigation-message encoder, or calibrated noise model. It establishes
//! code generation and delay/phase conventions for later acquisition/tracking.

use gpssim_gnss_core::constants::{GPS_CA_CHIP_RATE_HZ, GPS_CA_CODE_LENGTH, GPS_L1_HZ};

/// G2 phase-selection taps for GPS C/A PRN 1..=32, using 1-based stage numbers.
/// Each satellite in the constellation gets a unique PRN code delay. This ensures
/// the receiver can distinguish between each satellite in view, all of which 
/// broadcast on the same carrier frequency.
const G2_TAPS: [(usize, usize); 32] = [
    (2, 6),
    (3, 7),
    (4, 8),
    (5, 9),
    (1, 9),
    (2, 10),
    (1, 8),
    (2, 9),
    (3, 10),
    (2, 3),
    (3, 4),
    (5, 6),
    (6, 7),
    (7, 8),
    (8, 9),
    (9, 10),
    (1, 4),
    (2, 5),
    (3, 6),
    (4, 7),
    (5, 8),
    (6, 9),
    (1, 3),
    (4, 6),
    (5, 7),
    (6, 8),
    (7, 9),
    (8, 10),
    (1, 6),
    (2, 7),
    (3, 8),
    (4, 9),
];

/// Generate the 1023-chip GPS C/A Gold code for a PRN as +/-1 chips.
/// 1023-chip = 2**10 - 1, so requires a 10-bit register
pub fn ca_code(prn: u8) -> Option<[i8; GPS_CA_CODE_LENGTH]> {
    // Only 32 code taps have been defined
    if !(1..=32).contains(&prn) {
        return None;
    }
    // for the supplied PRN, tap positions tap_a and tap_b
    let (tap_a, tap_b) = G2_TAPS[(prn - 1) as usize];
    // make 10-element shift registers g1 and g2, initialize to all 1's
    let mut g1 = [1u8; 10];
    let mut g2 = [1u8; 10];
    // output code array initialized to 0's, will be overwritten
    let mut code = [0i8; GPS_CA_CODE_LENGTH];

    for chip in &mut code {
        // Exclusive OR the tapped position values
        // A one-index equation:
        // bit = G1[10] XOR (G2[tap_A] XOR G2[tab_B])
        let bit = g1[9] ^ g2[tap_a - 1] ^ g2[tap_b - 1];
        *chip = if bit == 0 { 1 } else { -1 };

        // Populate Linear-Feedback Shift Registers (LFSR)
        let g1_feedback = g1[2] ^ g1[9];
        let g2_feedback = g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9];
        shift_register(&mut g1, g1_feedback);
        shift_register(&mut g2, g2_feedback);
    }
    Some(code)
}

/// Implement a shift register on a mutable array.
/// Provide the feedback value to be inserted into the new
/// first position.
fn shift_register(register: &mut [u8; 10], feedback: u8) {
    for i in (1..10).rev() {
        register[i] = register[i - 1];
    }
    register[0] = feedback;
}

/// A sample having in-phase and quadrature-phase amplitude (I/Q)
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ComplexSample {
    pub i: f64,
    pub q: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SignalChannel {
    pub prn: u8,
    pub amplitude: f64,
    pub delay_s: f64,
    pub carrier_phase_rad: f64,
    pub doppler_hz: f64,
    pub data_bit: i8,
}

impl SignalChannel {
    /// Generate complex baseband samples at zero IF.
    ///
    /// The carrier phase advances with Doppler. The code phase is derived from
    /// delayed transmit time. `data_bit` is held constant over the block; a
    /// later navigation-message generator will supply time-varying bits.
    pub fn generate_baseband(
        &self,
        start_time_s: f64,
        sample_rate_hz: f64,
        sample_count: usize,
    ) -> Option<Vec<ComplexSample>> {
        let code = ca_code(self.prn)?;
        let data_sign = if self.data_bit < 0 { -1.0 } else { 1.0 };
        let mut samples = Vec::with_capacity(sample_count);

        for n in 0..sample_count {
            let t = start_time_s + n as f64 / sample_rate_hz;
            let transmit_time_s = t - self.delay_s;
            let chip_index = ((transmit_time_s * GPS_CA_CHIP_RATE_HZ).floor() as i64)
                .rem_euclid(GPS_CA_CODE_LENGTH as i64) as usize;
            let chip = code[chip_index] as f64;
            let phase = self.carrier_phase_rad
                + std::f64::consts::TAU * self.doppler_hz * (t - start_time_s);
            let value = self.amplitude * data_sign * chip;
            samples.push(ComplexSample {
                i: value * phase.cos(),
                q: value * phase.sin(),
            });
        }
        Some(samples)
    }
}

/// Carrier phase implied by geometric range, modulo 2*pi.
///
/// Sign convention: increasing range decreases received carrier phase for a
/// fixed transmit phase. Acquisition/tracking code must use the same convention.
pub fn carrier_phase_from_range_rad(range_m: f64) -> f64 {
    let cycles = GPS_L1_HZ * range_m / gpssim_gnss_core::constants::C_MPS;
    -std::f64::consts::TAU * cycles.fract()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ca_code_has_expected_length_and_balance() {
        let code = ca_code(1).unwrap();
        assert_eq!(code.len(), 1023);
        let sum: i32 = code.iter().map(|chip| *chip as i32).sum();
        // Gold codes are nearly balanced; exact sum depends on sign mapping.
        assert!(sum.abs() <= 65, "sum={sum}");
    }

    #[test]
    fn ca_code_autocorrelation_peaks_at_zero_lag() {
        let code = ca_code(7).unwrap();
        let zero_lag: i32 = code.iter().map(|chip| (*chip as i32).pow(2)).sum();
        assert_eq!(zero_lag, 1023);

        for lag in 1..1023 {
            let correlation: i32 = (0..1023)
                .map(|i| code[i] as i32 * code[(i + lag) % 1023] as i32)
                .sum();
            assert!(
                correlation.abs() <= 65,
                "lag={lag} correlation={correlation}"
            );
        }
    }

    #[test]
    fn invalid_prn_is_rejected() {
        assert!(ca_code(0).is_none());
        assert!(ca_code(33).is_none());
    }

    #[test]
    fn baseband_generation_produces_requested_samples() {
        let channel = SignalChannel {
            prn: 3,
            amplitude: 1.0,
            delay_s: 0.07,
            carrier_phase_rad: 0.0,
            doppler_hz: 1000.0,
            data_bit: 1,
        };
        let samples = channel.generate_baseband(0.0, 4.092e6, 4092).unwrap();
        assert_eq!(samples.len(), 4092);
        assert!(samples
            .iter()
            .all(|sample| sample.i.is_finite() && sample.q.is_finite()));
    }
}
