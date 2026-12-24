//! Core types and coordinate transformations for the GPS simulation.
//!
//! The initial Earth-rotation model is intentionally simple: ECI is a
//! J2000-like inertial frame and ECEF is obtained by rotating about Z through
//! GMST. A future ANISE/hifitime adapter should replace this with named
//! GCRF/EME2000 and ITRF frames plus Earth-orientation parameters.

use std::ops::{Add, Div, Mul, Neg, Sub};

pub mod constants {
    /// Speed of light, m/s.
    pub const C_MPS: f64 = 299_792_458.0;
    /// WGS84 gravitational parameter, m^3/s^2.
    pub const MU_EARTH_M3_S2: f64 = 3.986_004_418e14;
    /// WGS84 semi-major axis, m.
    pub const WGS84_A_M: f64 = 6_378_137.0;
    /// WGS84 flattening.
    pub const WGS84_F: f64 = 1.0 / 298.257_223_563;
    /// Earth rotation rate, rad/s.
    pub const OMEGA_EARTH_RAD_S: f64 = 7.292_115_0e-5;
    /// GPS L1 carrier frequency, Hz.
    pub const GPS_L1_HZ: f64 = 1_575.42e6;
    /// GPS L1 wavelength, m.
    pub const GPS_L1_WAVELENGTH_M: f64 = C_MPS / GPS_L1_HZ;
    /// GPS C/A chip rate, chips/s.
    pub const GPS_CA_CHIP_RATE_HZ: f64 = 1.023e6;
    /// GPS C/A code length, chips.
    pub const GPS_CA_CODE_LENGTH: usize = 1023;
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Vec3 {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl Vec3 {
    pub const ZERO: Self = Self::new(0.0, 0.0, 0.0);

    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    pub fn dot(self, other: Self) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    pub fn cross(self, other: Self) -> Self {
        Self::new(
            self.y * other.z - self.z * other.y,
            self.z * other.x - self.x * other.z,
            self.x * other.y - self.y * other.x,
        )
    }

    pub fn norm(self) -> f64 {
        self.dot(self).sqrt()
    }

    pub fn normalized(self) -> Self {
        let n = self.norm();
        if n == 0.0 {
            Self::ZERO
        } else {
            self / n
        }
    }

    pub fn to_array(self) -> [f64; 3] {
        [self.x, self.y, self.z]
    }
}

impl Add for Vec3 {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.x + rhs.x, self.y + rhs.y, self.z + rhs.z)
    }
}

impl Sub for Vec3 {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.x - rhs.x, self.y - rhs.y, self.z - rhs.z)
    }
}

impl Neg for Vec3 {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.x, -self.y, -self.z)
    }
}

impl Mul<f64> for Vec3 {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self {
        Self::new(self.x * rhs, self.y * rhs, self.z * rhs)
    }
}

impl Div<f64> for Vec3 {
    type Output = Self;
    fn div(self, rhs: f64) -> Self {
        Self::new(self.x / rhs, self.y / rhs, self.z / rhs)
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PositionEci(pub Vec3);
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VelocityEci(pub Vec3);
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PositionEcef(pub Vec3);
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VelocityEcef(pub Vec3);

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StateEci {
    pub position: PositionEci,
    pub velocity: VelocityEci,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StateEcef {
    pub position: PositionEcef,
    pub velocity: VelocityEcef,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Geodetic {
    pub lat_rad: f64,
    pub lon_rad: f64,
    pub height_m: f64,
}

impl Geodetic {
    pub fn from_degrees(lat_deg: f64, lon_deg: f64, height_m: f64) -> Self {
        Self {
            lat_rad: lat_deg.to_radians(),
            lon_rad: lon_deg.to_radians(),
            height_m,
        }
    }

    pub fn lat_deg(self) -> f64 {
        self.lat_rad.to_degrees()
    }

    pub fn lon_deg(self) -> f64 {
        self.lon_rad.to_degrees()
    }
}

/// Simple Earth-rotation model anchored at a scenario epoch.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EarthRotation {
    pub gmst0_rad: f64,
}

impl EarthRotation {
    pub fn new(gmst0_rad: f64) -> Self {
        Self { gmst0_rad }
    }

    pub fn gmst_rad(&self, t_s: f64) -> f64 {
        wrap_angle(self.gmst0_rad + constants::OMEGA_EARTH_RAD_S * t_s)
    }

    pub fn eci_to_ecef_position(&self, position: PositionEci, t_s: f64) -> PositionEcef {
        PositionEcef(rotate_z(position.0, -self.gmst_rad(t_s)))
    }

    pub fn ecef_to_eci_position(&self, position: PositionEcef, t_s: f64) -> PositionEci {
        PositionEci(rotate_z(position.0, self.gmst_rad(t_s)))
    }

    pub fn eci_to_ecef_state(&self, state: StateEci, t_s: f64) -> StateEcef {
        let position = self.eci_to_ecef_position(state.position, t_s);
        let rotated_velocity = rotate_z(state.velocity.0, -self.gmst_rad(t_s));
        let omega = Vec3::new(0.0, 0.0, constants::OMEGA_EARTH_RAD_S);
        StateEcef {
            position,
            velocity: VelocityEcef(rotated_velocity - omega.cross(position.0)),
        }
    }

    pub fn ecef_to_eci_state(&self, state: StateEcef, t_s: f64) -> StateEci {
        let position = self.ecef_to_eci_position(state.position, t_s);
        let omega = Vec3::new(0.0, 0.0, constants::OMEGA_EARTH_RAD_S);
        let inertial_velocity_ecef = state.velocity.0 + omega.cross(state.position.0);
        StateEci {
            position,
            velocity: VelocityEci(rotate_z(inertial_velocity_ecef, self.gmst_rad(t_s))),
        }
    }
}

pub fn rotate_z(v: Vec3, angle_rad: f64) -> Vec3 {
    let (s, c) = angle_rad.sin_cos();
    Vec3::new(c * v.x - s * v.y, s * v.x + c * v.y, v.z)
}

pub fn wrap_angle(angle_rad: f64) -> f64 {
    let two_pi = std::f64::consts::TAU;
    let mut wrapped = angle_rad % two_pi;
    if wrapped < 0.0 {
        wrapped += two_pi;
    }
    wrapped
}

pub fn geodetic_to_ecef(geodetic: Geodetic) -> PositionEcef {
    let a = constants::WGS84_A_M;
    let f = constants::WGS84_F;
    let e2 = f * (2.0 - f);
    let (sin_lat, cos_lat) = geodetic.lat_rad.sin_cos();
    let (sin_lon, cos_lon) = geodetic.lon_rad.sin_cos();
    let n = a / (1.0 - e2 * sin_lat * sin_lat).sqrt();

    PositionEcef(Vec3::new(
        (n + geodetic.height_m) * cos_lat * cos_lon,
        (n + geodetic.height_m) * cos_lat * sin_lon,
        (n * (1.0 - e2) + geodetic.height_m) * sin_lat,
    ))
}

pub fn ecef_to_geodetic(position: PositionEcef) -> Geodetic {
    let a = constants::WGS84_A_M;
    let f = constants::WGS84_F;
    let b = a * (1.0 - f);
    let e2 = f * (2.0 - f);
    let ep2 = (a * a - b * b) / (b * b);

    let p = (position.0.x * position.0.x + position.0.y * position.0.y).sqrt();
    let lon = position.0.y.atan2(position.0.x);
    let theta = (position.0.z * a).atan2(p * b);
    let (sin_theta, cos_theta) = theta.sin_cos();
    let lat = (position.0.z + ep2 * b * sin_theta.powi(3)).atan2(p - e2 * a * cos_theta.powi(3));

    let (sin_lat, cos_lat) = lat.sin_cos();
    let n = a / (1.0 - e2 * sin_lat * sin_lat).sqrt();
    let height = if cos_lat.abs() > 1.0e-12 {
        p / cos_lat - n
    } else {
        position.0.z.abs() - b
    };

    Geodetic {
        lat_rad: lat,
        lon_rad: lon,
        height_m: height,
    }
}

/// East, north, and up unit vectors expressed in ECEF at a geodetic location.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EnuBasis {
    pub east_ecef: Vec3,
    pub north_ecef: Vec3,
    pub up_ecef: Vec3,
}

impl EnuBasis {
    pub fn at(geodetic: Geodetic) -> Self {
        let (sin_lat, cos_lat) = geodetic.lat_rad.sin_cos();
        let (sin_lon, cos_lon) = geodetic.lon_rad.sin_cos();
        Self {
            east_ecef: Vec3::new(-sin_lon, cos_lon, 0.0),
            north_ecef: Vec3::new(-sin_lat * cos_lon, -sin_lat * sin_lon, cos_lat),
            up_ecef: Vec3::new(cos_lat * cos_lon, cos_lat * sin_lon, sin_lat),
        }
    }

    pub fn ecef_delta_to_enu(&self, delta_ecef: Vec3) -> Vec3 {
        Vec3::new(
            delta_ecef.dot(self.east_ecef),
            delta_ecef.dot(self.north_ecef),
            delta_ecef.dot(self.up_ecef),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn assert_vec_close(actual: Vec3, expected: Vec3, tol: f64) {
        assert!(
            (actual - expected).norm() < tol,
            "actual={actual:?} expected={expected:?}"
        );
    }

    #[test]
    fn eci_ecef_round_trip() {
        let earth = EarthRotation::new(0.7);
        let state = StateEci {
            position: PositionEci(Vec3::new(7_000_000.0, -2_000_000.0, 3_000_000.0)),
            velocity: VelocityEci(Vec3::new(100.0, 7_400.0, -500.0)),
        };
        let round_trip = earth.ecef_to_eci_state(earth.eci_to_ecef_state(state, 1234.0), 1234.0);
        assert_vec_close(round_trip.position.0, state.position.0, 1.0e-6);
        assert_vec_close(round_trip.velocity.0, state.velocity.0, 1.0e-9);
    }

    #[test]
    fn geodetic_round_trip() {
        let original = Geodetic::from_degrees(39.7294, -84.1133, 250.0);
        let recovered = ecef_to_geodetic(geodetic_to_ecef(original));
        assert!((recovered.lat_deg() - original.lat_deg()).abs() < 1.0e-9);
        assert!((recovered.lon_deg() - original.lon_deg()).abs() < 1.0e-9);
        assert!((recovered.height_m - original.height_m).abs() < 1.0e-5);
    }

    #[test]
    fn enu_up_points_away_from_earth() {
        let geodetic = Geodetic::from_degrees(0.0, 0.0, 0.0);
        let basis = EnuBasis::at(geodetic);
        assert_vec_close(basis.up_ecef, Vec3::new(1.0, 0.0, 0.0), 1.0e-12);
        assert_vec_close(basis.east_ecef, Vec3::new(0.0, 1.0, 0.0), 1.0e-12);
        assert_vec_close(basis.north_ecef, Vec3::new(0.0, 0.0, 1.0), 1.0e-12);
    }
}
