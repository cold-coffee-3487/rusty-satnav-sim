//! Navigation estimation: epoch WLS and an eight-state EKF.
//!
//! Filter state: ECI position (m), ECI velocity (m/s), receiver clock bias
//! expressed as c*dt (m), and clock drift expressed as c*dt_dot (m/s).

use gpssim_gnss_core::{EarthRotation, EnuBasis, Vec3};
use gpssim_observables::Observation;
use nalgebra::{Matrix4, SMatrix, SVector, Vector4};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WlsSolution {
    pub position_eci_m: Vec3,
    pub clock_bias_m: f64,
    pub covariance: Matrix4<f64>,
    pub residuals_m: [f64; 32],
    pub residual_count: usize,
    pub iterations: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NavError {
    InsufficientObservations,
    SingularGeometry,
    DidNotConverge,
}

/// Solve receiver ECI position and clock bias from pseudoranges.
///
/// `initial_position_eci_m` should be a rough prior, not truth, in normal use.
/// The demo intentionally starts offset from truth to show convergence.
pub fn solve_wls(
    observations: &[Observation],
    initial_position_eci_m: Vec3,
    initial_clock_bias_m: f64,
    pseudorange_sigma_m: f64,
) -> Result<WlsSolution, NavError> {
    if observations.len() < 4 {
        return Err(NavError::InsufficientObservations);
    }

    let mut state = Vector4::new(
        initial_position_eci_m.x,
        initial_position_eci_m.y,
        initial_position_eci_m.z,
        initial_clock_bias_m,
    );
    let weight = 1.0 / (pseudorange_sigma_m * pseudorange_sigma_m);
    let mut covariance = Matrix4::zeros();
    let mut iterations = 0;

    for iteration in 0..20 {
        iterations = iteration + 1;
        let mut normal = Matrix4::zeros();
        let mut gradient = Vector4::zeros();

        for observation in observations {
            let satellite = observation.satellite_state_eci.position.0;
            let delta = Vec3::new(state.x, state.y, state.z) - satellite;
            let predicted_range = delta.norm();
            if predicted_range == 0.0 {
                return Err(NavError::SingularGeometry);
            }
            let predicted_pseudorange = predicted_range + state.w;
            let residual = observation.pseudorange_m - predicted_pseudorange;
            let h = Vector4::new(
                delta.x / predicted_range,
                delta.y / predicted_range,
                delta.z / predicted_range,
                1.0,
            );
            normal += weight * (h * h.transpose());
            gradient += weight * h * residual;
        }

        let Some(normal_inverse) = normal.try_inverse() else {
            return Err(NavError::SingularGeometry);
        };
        covariance = normal_inverse;
        let step = normal_inverse * gradient;
        state += step;
        if step.norm() < 1.0e-7 {
            break;
        }
        if iteration == 19 {
            return Err(NavError::DidNotConverge);
        }
    }

    let mut residuals_m = [0.0; 32];
    let residual_count = observations.len().min(32);
    for (i, observation) in observations.iter().take(residual_count).enumerate() {
        let satellite = observation.satellite_state_eci.position.0;
        let predicted = (Vec3::new(state.x, state.y, state.z) - satellite).norm() + state.w;
        residuals_m[i] = observation.pseudorange_m - predicted;
    }

    Ok(WlsSolution {
        position_eci_m: Vec3::new(state.x, state.y, state.z),
        clock_bias_m: state.w,
        covariance,
        residuals_m,
        residual_count,
        iterations,
    })
}

pub type EkfState = SVector<f64, 8>;
pub type EkfCovariance = SMatrix<f64, 8, 8>;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EkfConfig {
    pub acceleration_process_noise_mps2: f64,
    pub clock_bias_process_noise_m: f64,
    pub clock_drift_process_noise_mps: f64,
    pub pseudorange_sigma_m: f64,
}

impl Default for EkfConfig {
    fn default() -> Self {
        Self {
            acceleration_process_noise_mps2: 0.5,
            clock_bias_process_noise_m: 1.0,
            clock_drift_process_noise_mps: 0.1,
            pseudorange_sigma_m: 3.0,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Ekf {
    pub state: EkfState,
    pub covariance: EkfCovariance,
    pub config: EkfConfig,
}

impl Ekf {
    pub fn new(
        position_eci_m: Vec3,
        velocity_eci_mps: Vec3,
        clock_bias_m: f64,
        clock_drift_mps: f64,
        config: EkfConfig,
    ) -> Self {
        let state = EkfState::from_row_slice(&[
            position_eci_m.x,
            position_eci_m.y,
            position_eci_m.z,
            velocity_eci_mps.x,
            velocity_eci_mps.y,
            velocity_eci_mps.z,
            clock_bias_m,
            clock_drift_mps,
        ]);
        let mut covariance = EkfCovariance::zeros();
        for i in 0..3 {
            covariance[(i, i)] = 100.0_f64.powi(2);
            covariance[(i + 3, i + 3)] = 10.0_f64.powi(2);
        }
        covariance[(6, 6)] = 300.0_f64.powi(2);
        covariance[(7, 7)] = 10.0_f64.powi(2);
        Self {
            state,
            covariance,
            config,
        }
    }

    pub fn position_eci_m(&self) -> Vec3 {
        Vec3::new(self.state[0], self.state[1], self.state[2])
    }

    pub fn velocity_eci_mps(&self) -> Vec3 {
        Vec3::new(self.state[3], self.state[4], self.state[5])
    }

    pub fn clock_bias_m(&self) -> f64 {
        self.state[6]
    }

    pub fn clock_drift_mps(&self) -> f64 {
        self.state[7]
    }

    pub fn predict(&mut self, dt_s: f64) {
        if dt_s == 0.0 {
            return;
        }
        let mut transition = EkfCovariance::identity();
        for axis in 0..3 {
            transition[(axis, axis + 3)] = dt_s;
        }
        transition[(6, 7)] = dt_s;

        self.state = transition * self.state;

        let mut process_noise = EkfCovariance::zeros();
        let accel_var = self.config.acceleration_process_noise_mps2.powi(2);
        for axis in 0..3 {
            process_noise[(axis, axis)] = accel_var * dt_s.powi(4) / 4.0;
            process_noise[(axis, axis + 3)] = accel_var * dt_s.powi(3) / 2.0;
            process_noise[(axis + 3, axis)] = accel_var * dt_s.powi(3) / 2.0;
            process_noise[(axis + 3, axis + 3)] = accel_var * dt_s.powi(2);
        }
        process_noise[(6, 6)] = self.config.clock_bias_process_noise_m.powi(2) * dt_s;
        process_noise[(7, 7)] = self.config.clock_drift_process_noise_mps.powi(2) * dt_s;

        self.covariance = transition * self.covariance * transition.transpose() + process_noise;
        self.symmetrize_covariance();
    }

    /// Sequential scalar pseudorange update. Returns innovation in meters.
    pub fn update_pseudorange(&mut self, observation: &Observation) -> f64 {
        let receiver_position = self.position_eci_m();
        let satellite_position = observation.satellite_state_eci.position.0;
        let delta = receiver_position - satellite_position;
        let predicted_range = delta.norm();
        let predicted_pseudorange = predicted_range + self.clock_bias_m();
        let innovation = observation.pseudorange_m - predicted_pseudorange;

        let mut h = SVector::<f64, 8>::zeros();
        if predicted_range > 0.0 {
            h[0] = delta.x / predicted_range;
            h[1] = delta.y / predicted_range;
            h[2] = delta.z / predicted_range;
        }
        h[6] = 1.0;

        let r = self.config.pseudorange_sigma_m.powi(2);
        let innovation_variance = (h.transpose() * self.covariance * h)[0] + r;
        let kalman_gain = self.covariance * h / innovation_variance;
        self.state += kalman_gain * innovation;

        // Joseph covariance form for numerical symmetry/positive semidefiniteness.
        let identity = EkfCovariance::identity();
        let a = identity - kalman_gain * h.transpose();
        self.covariance =
            a * self.covariance * a.transpose() + kalman_gain * r * kalman_gain.transpose();
        self.symmetrize_covariance();
        innovation
    }

    pub fn update_pseudoranges(&mut self, observations: &[Observation]) -> Vec<f64> {
        observations
            .iter()
            .map(|observation| self.update_pseudorange(observation))
            .collect()
    }

    fn symmetrize_covariance(&mut self) {
        self.covariance = (self.covariance + self.covariance.transpose()) * 0.5;
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ErrorMetrics {
    pub eci_error_m: Vec3,
    pub ecef_error_m: Vec3,
    pub enu_error_m: Vec3,
    pub horizontal_error_m: f64,
    pub vertical_error_m: f64,
    pub three_dimensional_error_m: f64,
}

pub fn position_error_metrics(
    truth_position_eci_m: Vec3,
    estimate_position_eci_m: Vec3,
    earth: EarthRotation,
    t_s: f64,
) -> ErrorMetrics {
    let eci_error = estimate_position_eci_m - truth_position_eci_m;
    let truth_ecef =
        earth.eci_to_ecef_position(gpssim_gnss_core::PositionEci(truth_position_eci_m), t_s);
    let estimate_ecef =
        earth.eci_to_ecef_position(gpssim_gnss_core::PositionEci(estimate_position_eci_m), t_s);
    let ecef_error = estimate_ecef.0 - truth_ecef.0;
    let truth_geodetic = gpssim_gnss_core::ecef_to_geodetic(truth_ecef);
    let enu_error = EnuBasis::at(truth_geodetic).ecef_delta_to_enu(ecef_error);

    ErrorMetrics {
        eci_error_m: eci_error,
        ecef_error_m: ecef_error,
        enu_error_m: enu_error,
        horizontal_error_m: (enu_error.x.powi(2) + enu_error.y.powi(2)).sqrt(),
        vertical_error_m: enu_error.z.abs(),
        three_dimensional_error_m: eci_error.norm(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use gpssim_constellation::WalkerConfig;
    use gpssim_gnss_core::{geodetic_to_ecef, Geodetic, StateEcef, VelocityEcef};
    use gpssim_observables::{generate_observations, ObservationConfig, ReceiverTruth};

    fn scenario() -> (EarthRotation, ReceiverTruth, Vec<Observation>) {
        let earth = EarthRotation::new(1.0);
        let ecef = geodetic_to_ecef(Geodetic::from_degrees(39.7294, -84.1133, 250.0));
        let state_eci = earth.ecef_to_eci_state(
            StateEcef {
                position: ecef,
                velocity: VelocityEcef(Vec3::ZERO),
            },
            0.0,
        );
        let receiver = ReceiverTruth {
            state_eci,
            clock_bias_s: 2.0e-6,
            clock_drift_s_per_s: 0.0,
        };
        let satellites = WalkerConfig::gps_like().build();
        let observations = generate_observations(
            &satellites,
            receiver,
            earth,
            0.0,
            ObservationConfig::default(),
        );
        (earth, receiver, observations)
    }

    #[test]
    fn wls_recovers_noiseless_truth() {
        let (_earth, receiver, observations) = scenario();
        let initial = receiver.state_eci.position.0 + Vec3::new(1000.0, -500.0, 250.0);
        let solution = solve_wls(&observations, initial, 0.0, 3.0).unwrap();
        let position_error = (solution.position_eci_m - receiver.state_eci.position.0).norm();
        assert!(position_error < 1.0e-5, "position_error={position_error}");
        assert!((solution.clock_bias_m - 599.584916).abs() < 1.0e-5);
    }

    #[test]
    fn ekf_update_reduces_position_error() {
        let (_earth, receiver, observations) = scenario();
        let initial_position = receiver.state_eci.position.0 + Vec3::new(100.0, -50.0, 25.0);
        let mut ekf = Ekf::new(
            initial_position,
            receiver.state_eci.velocity.0,
            0.0,
            0.0,
            EkfConfig::default(),
        );
        let before = (ekf.position_eci_m() - receiver.state_eci.position.0).norm();
        ekf.update_pseudoranges(&observations);
        let after = (ekf.position_eci_m() - receiver.state_eci.position.0).norm();
        assert!(after < before, "before={before} after={after}");
        assert!(after < 20.0, "after={after}");
    }

    #[test]
    fn error_metrics_report_enu_components() {
        let (earth, receiver, _observations) = scenario();
        let estimate = receiver.state_eci.position.0 + Vec3::new(3.0, 4.0, 0.0);
        let metrics = position_error_metrics(receiver.state_eci.position.0, estimate, earth, 0.0);
        assert!((metrics.three_dimensional_error_m - 5.0).abs() < 1.0e-9);
        assert!(metrics.horizontal_error_m > 0.0);
    }
}
