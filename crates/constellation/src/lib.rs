//! Synthetic satellite constellation truth.
//!
//! The first version uses Keplerian elements and two-body propagation. That is
//! enough for geometry, observables, and navigation-filter development. J2 and
//! numerical propagation belong behind the same satellite-state interface.

use gpssim_gnss_core::constants::MU_EARTH_M3_S2;
use gpssim_gnss_core::{PositionEci, StateEci, Vec3, VelocityEci};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct KeplerianElements {
    pub semi_major_axis_m: f64,
    pub eccentricity: f64,
    pub inclination_rad: f64,
    pub raan_rad: f64,
    pub argument_of_perigee_rad: f64,
    pub mean_anomaly_at_epoch_rad: f64,
    pub epoch_s: f64,
}

impl KeplerianElements {
    pub fn mean_motion_rad_s(&self) -> f64 {
        (MU_EARTH_M3_S2 / self.semi_major_axis_m.powi(3)).sqrt()
    }

    pub fn period_s(&self) -> f64 {
        std::f64::consts::TAU / self.mean_motion_rad_s()
    }

    pub fn state_at(&self, t_s: f64) -> StateEci {
        let mean_anomaly = wrap_pi(
            self.mean_anomaly_at_epoch_rad + self.mean_motion_rad_s() * (t_s - self.epoch_s),
        );
        let eccentric_anomaly = solve_kepler(mean_anomaly, self.eccentricity);
        let (sin_e, cos_e) = eccentric_anomaly.sin_cos();
        let sqrt_one_minus_e2 = (1.0 - self.eccentricity * self.eccentricity).sqrt();

        let true_anomaly = (sqrt_one_minus_e2 * sin_e).atan2(cos_e - self.eccentricity);
        let radius_m = self.semi_major_axis_m * (1.0 - self.eccentricity * cos_e);

        // Perifocal coordinates.
        let position_pf = Vec3::new(
            radius_m * true_anomaly.cos(),
            radius_m * true_anomaly.sin(),
            0.0,
        );
        let semi_latus_rectum = self.semi_major_axis_m * (1.0 - self.eccentricity.powi(2));
        let velocity_scale = (MU_EARTH_M3_S2 / semi_latus_rectum).sqrt();
        let velocity_pf = Vec3::new(
            -velocity_scale * true_anomaly.sin(),
            velocity_scale * (self.eccentricity + true_anomaly.cos()),
            0.0,
        );

        StateEci {
            position: PositionEci(perifocal_to_eci(position_pf, self)),
            velocity: VelocityEci(perifocal_to_eci(velocity_pf, self)),
        }
    }
}

fn perifocal_to_eci(v: Vec3, elements: &KeplerianElements) -> Vec3 {
    let (sin_raan, cos_raan) = elements.raan_rad.sin_cos();
    let (sin_inc, cos_inc) = elements.inclination_rad.sin_cos();
    let (sin_argp, cos_argp) = elements.argument_of_perigee_rad.sin_cos();

    // R = Rz(RAAN) * Rx(inclination) * Rz(argument of perigee)
    Vec3::new(
        (cos_raan * cos_argp - sin_raan * sin_argp * cos_inc) * v.x
            + (-cos_raan * sin_argp - sin_raan * cos_argp * cos_inc) * v.y
            + (sin_raan * sin_inc) * v.z,
        (sin_raan * cos_argp + cos_raan * sin_argp * cos_inc) * v.x
            + (-sin_raan * sin_argp + cos_raan * cos_argp * cos_inc) * v.y
            + (-cos_raan * sin_inc) * v.z,
        (sin_argp * sin_inc) * v.x + (cos_argp * sin_inc) * v.y + cos_inc * v.z,
    )
}

pub fn solve_kepler(mean_anomaly_rad: f64, eccentricity: f64) -> f64 {
    let mut eccentric_anomaly = if eccentricity < 0.8 {
        mean_anomaly_rad
    } else {
        std::f64::consts::PI
    };

    for _ in 0..50 {
        let f = eccentric_anomaly - eccentricity * eccentric_anomaly.sin() - mean_anomaly_rad;
        let df = 1.0 - eccentricity * eccentric_anomaly.cos();
        let step = -f / df;
        eccentric_anomaly += step;
        if step.abs() < 1.0e-13 {
            break;
        }
    }
    eccentric_anomaly
}

fn wrap_pi(angle_rad: f64) -> f64 {
    let mut wrapped = (angle_rad + std::f64::consts::PI) % std::f64::consts::TAU;
    if wrapped < 0.0 {
        wrapped += std::f64::consts::TAU;
    }
    wrapped - std::f64::consts::PI
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Satellite {
    pub prn: u8,
    pub elements: KeplerianElements,
    pub clock_bias_s: f64,
    pub clock_drift_s_per_s: f64,
}

impl Satellite {
    pub fn state_at(&self, t_s: f64) -> StateEci {
        self.elements.state_at(t_s)
    }

    pub fn clock_bias_at(&self, t_s: f64) -> f64 {
        self.clock_bias_s + self.clock_drift_s_per_s * t_s
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WalkerConfig {
    pub total_satellites: usize,
    pub planes: usize,
    pub phasing: usize,
    pub semi_major_axis_m: f64,
    pub inclination_rad: f64,
    pub eccentricity: f64,
}

impl WalkerConfig {
    pub fn gps_like() -> Self {
        Self {
            total_satellites: 24,
            planes: 6,
            phasing: 1,
            semi_major_axis_m: 26_560_000.0,
            inclination_rad: 55.0_f64.to_radians(),
            eccentricity: 0.001,
        }
    }

    pub fn build(&self) -> Vec<Satellite> {
        assert!(self.planes > 0);
        assert_eq!(self.total_satellites % self.planes, 0);
        let satellites_per_plane = self.total_satellites / self.planes;
        let mut satellites = Vec::with_capacity(self.total_satellites);

        for plane in 0..self.planes {
            for slot in 0..satellites_per_plane {
                let prn = (plane * satellites_per_plane + slot + 1) as u8;
                let raan = std::f64::consts::TAU * plane as f64 / self.planes as f64;
                let phase_offset = std::f64::consts::TAU * self.phasing as f64 * plane as f64
                    / self.total_satellites as f64;
                let mean_anomaly = std::f64::consts::TAU * slot as f64
                    / satellites_per_plane as f64
                    + phase_offset;

                satellites.push(Satellite {
                    prn,
                    elements: KeplerianElements {
                        semi_major_axis_m: self.semi_major_axis_m,
                        eccentricity: self.eccentricity,
                        inclination_rad: self.inclination_rad,
                        raan_rad: raan,
                        argument_of_perigee_rad: 0.0,
                        mean_anomaly_at_epoch_rad: mean_anomaly,
                        epoch_s: 0.0,
                    },
                    clock_bias_s: 0.0,
                    clock_drift_s_per_s: 0.0,
                });
            }
        }
        satellites
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gps_like_constellation_has_24_satellites() {
        let satellites = WalkerConfig::gps_like().build();
        assert_eq!(satellites.len(), 24);
        assert_eq!(satellites[0].prn, 1);
        assert_eq!(satellites[23].prn, 24);
    }

    #[test]
    fn circular_orbit_radius_and_speed_are_sane() {
        let satellite = WalkerConfig::gps_like().build()[0];
        let state = satellite.state_at(3600.0);
        let radius_km = state.position.0.norm() / 1000.0;
        let speed_km_s = state.velocity.0.norm() / 1000.0;
        assert!(
            (26_500.0..26_620.0).contains(&radius_km),
            "radius={radius_km}"
        );
        assert!((3.8..3.95).contains(&speed_km_s), "speed={speed_km_s}");
    }

    #[test]
    fn kepler_solver_converges() {
        let mean_anomaly = 1.234;
        let eccentricity = 0.2;
        let eccentric_anomaly = solve_kepler(mean_anomaly, eccentricity);
        let recovered = eccentric_anomaly - eccentricity * eccentric_anomaly.sin();
        assert!((recovered - mean_anomaly).abs() < 1.0e-12);
    }
}
