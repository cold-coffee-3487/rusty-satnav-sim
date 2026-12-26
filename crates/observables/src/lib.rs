//! Pseudorange and Doppler observable generation.
//!
//! This layer is the bridge between truth and estimation. It deliberately
//! emits measurements rather than exposing receiver truth to the nav filter.

use gpssim_constellation::Satellite;
use gpssim_gnss_core::constants::{C_MPS, GPS_L1_WAVELENGTH_M};
use gpssim_gnss_core::{
    ecef_to_geodetic, geodetic_to_ecef, EarthRotation, EnuBasis, Geodetic, StateEci, Vec3,
};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReceiverTruth {
    pub state_eci: StateEci,
    pub clock_bias_s: f64,
    pub clock_drift_s_per_s: f64,
    pub earth_rotation: EarthRotation,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Observation {
    pub prn: u8,
    pub receive_time_s: f64,
    pub transmit_time_s: f64,
    pub light_time_s: f64,
    pub satellite_state_eci: StateEci,
    pub geometric_range_m: f64,
    pub pseudorange_m: f64,
    pub geometric_range_rate_mps: f64,
    pub pseudorange_rate_mps: f64,
    pub doppler_hz: f64,
    pub elevation_rad: f64,
    pub azimuth_rad: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ObservationConfig {
    pub elevation_mask_rad: f64,
}

impl Default for ObservationConfig {
    fn default() -> Self {
        Self {
            elevation_mask_rad: 10.0_f64.to_radians(),
        }
    }
}

/// Generate truth observations for a given satellite and receiver pair
pub fn generate_observations(
    satellites: &[Satellite],
    receiver: ReceiverTruth,
    receive_time_s: f64,
    config: ObservationConfig,
) -> Vec<Observation> {
    satellites
        .iter()
        .filter_map(|satellite| {
            observation_for_satellite(satellite, receiver, receiver.earth_rotation, receive_time_s)
        })
        .filter(|observation| observation.elevation_rad >= config.elevation_mask_rad)
        .collect()
}

/// Generate an observation against the specified satellite at the specified receiver.
/// Since this is simulation, we need to iteratively solve for a plausible satellite
/// location at time-of-transmit, inferred using time-of-receive.
pub fn observation_for_satellite(
    satellite: &Satellite,
    receiver: ReceiverTruth,
    earth: EarthRotation,
    receive_time_s: f64,
) -> Option<Observation> {
    // Solve tau = |r_sat(t_rx - tau) - r_rx(t_rx)| / c by fixed-point iteration.
    let mut light_time_s = 0.07;
    for _ in 0..10 {
        let satellite_state = satellite.state_at(receive_time_s - light_time_s);
        let range_m = (satellite_state.position.0 - receiver.state_eci.position.0).norm();
        let updated = range_m / C_MPS;
        if (updated - light_time_s).abs() < 1.0e-12 {
            light_time_s = updated;
            break;
        }
        light_time_s = updated;
    }
    // light_time_s = "truth" travel time between satellite and receiver.
    // This truth time is not known to a real receiver, though. It must
    // be inferred from the PRN code sequence at time-of-receipt.
    let transmit_time_s = receive_time_s - light_time_s;
    // truth satellite position at transmit
    let satellite_state = satellite.state_at(transmit_time_s);
    let delta_eci = satellite_state.position.0 - receiver.state_eci.position.0;
    let geometric_range_m = delta_eci.norm();
    if geometric_range_m == 0.0 {
        return None;
    }
    let line_of_sight_eci = delta_eci / geometric_range_m;
    // range-rate will lead to a truth Doppler frequency and phase shift
    let geometric_range_rate_mps =
        line_of_sight_eci.dot(satellite_state.velocity.0 - receiver.state_eci.velocity.0);

    let satellite_clock_bias_s = satellite.clock_bias_at(transmit_time_s);
    // pseudorange is the actual range plus a range offset due to clock bias
    let pseudorange_m =
        geometric_range_m + C_MPS * (receiver.clock_bias_s - satellite_clock_bias_s);
    // apparent range rate including clock drift
    let pseudorange_rate_mps = geometric_range_rate_mps
        + C_MPS * (receiver.clock_drift_s_per_s - satellite.clock_drift_s_per_s);
    // apparent Doppler frequency shift, in Hertz
    let doppler_hz = -geometric_range_rate_mps / GPS_L1_WAVELENGTH_M;
    // line-of-sight angles from receiver to satellite
    let (elevation_rad, azimuth_rad) =
        look_angles(satellite_state, receiver.state_eci, earth, receive_time_s);

    Some(Observation {
        prn: satellite.prn,
        receive_time_s,
        transmit_time_s,
        light_time_s,
        satellite_state_eci: satellite_state,
        geometric_range_m,
        pseudorange_m,
        geometric_range_rate_mps,
        pseudorange_rate_mps,
        doppler_hz,
        elevation_rad,
        azimuth_rad,
    })
}

// Determine look angles from receiver to satellite
fn look_angles(
    satellite_state_eci: StateEci,
    receiver_state_eci: StateEci,
    earth: EarthRotation,
    t_s: f64,
) -> (f64, f64) {
    let receiver_ecef = earth.eci_to_ecef_state(receiver_state_eci, t_s);
    let satellite_ecef = earth.eci_to_ecef_state(satellite_state_eci, t_s);
    let receiver_geodetic = ecef_to_geodetic(receiver_ecef.position);
    let basis = EnuBasis::at(receiver_geodetic);
    // vector from receiver-to-satellite in ECEF coordinates, converted to ENU receiver frame
    let enu = basis.ecef_delta_to_enu(satellite_ecef.position.0 - receiver_ecef.position.0);
    // compute line-of-sight angles in ENU frame (the receiver's perspective)
    let horizontal = (enu.x * enu.x + enu.y * enu.y).sqrt();
    let elevation = enu.z.atan2(horizontal);
    let azimuth = enu.x.atan2(enu.y);
    (elevation, azimuth)
}

/// Compute magnitude of line-of-sight in ECI coordinates
pub fn line_of_sight_eci(observation: &Observation, receiver_position_eci: Vec3) -> Vec3 {
    (observation.satellite_state_eci.position.0 - receiver_position_eci).normalized()
}

/// Generate a receiver location for a specified latitude, longitude, height above elipsoid,
/// and GMST Earth rotation in radians.
pub fn generate_receiver_location(
    lat_deg: f64,
    lon_deg: f64,
    height_m: f64,
    gmst0_rad: f64,
) -> ReceiverTruth {
    let earth = EarthRotation::new(gmst0_rad);
    let ecef = geodetic_to_ecef(Geodetic::from_degrees(lat_deg, lon_deg, height_m));
    let state_eci = earth.ecef_to_eci_state(
        gpssim_gnss_core::StateEcef {
            position: ecef,
            velocity: gpssim_gnss_core::VelocityEcef(Vec3::ZERO),
        },
        0.0,
    );
    ReceiverTruth {
        state_eci,
        clock_bias_s: 1.0e-6,
        clock_drift_s_per_s: 0.0,
        earth_rotation: earth,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gpssim_constellation::WalkerConfig;
    use gpssim_gnss_core::{PositionEci, VelocityEci};

    #[test]
    fn generates_visible_observations_with_sane_ranges() {
        //let earth = EarthRotation::new(1.0);
        let satellites = WalkerConfig::gps_like().build();
        let receiver = generate_receiver_location(-40.0, 30.0, 1000.0, 1.0);
        let observations =
            generate_observations(&satellites, receiver, 0.0, ObservationConfig::default());

        assert!(observations.len() >= 4, "visible={}", observations.len());
        for observation in observations {
            assert!((18_000_000.0..28_000_000.0).contains(&observation.geometric_range_m));
            assert!((0.06..0.095).contains(&observation.light_time_s));
            assert!(observation.elevation_rad >= 10.0_f64.to_radians());
            // Receiver clock bias is +1 us, so pseudorange exceeds geometric range
            // by about 300 m when satellite clock bias is zero.
            assert!(
                (observation.pseudorange_m - observation.geometric_range_m - 299.792458).abs()
                    < 1.0e-6
            );
        }
    }

    #[test]
    fn receiver_truth_type_keeps_eci_explicit() {
        let receiver = ReceiverTruth {
            state_eci: StateEci {
                position: PositionEci(Vec3::new(1.0, 2.0, 3.0)),
                velocity: VelocityEci(Vec3::ZERO),
            },
            clock_bias_s: 0.0,
            clock_drift_s_per_s: 0.0,
            // a fake value
            earth_rotation: EarthRotation { gmst0_rad: 0.0 },
        };
        assert_eq!(receiver.state_eci.position.0.x, 1.0);
    }
}
