//! Minimal Cesium CZML export.
//!
//! Positions supplied to this crate must already be ECEF Cartesian meters,
//! which is Cesium's fixed frame. Time samples are seconds since the CZML
//! document epoch.

use gpssim_gnss_core::Vec3;
use serde_json::{json, Value};

#[derive(Debug, Clone, PartialEq)]
pub struct Trajectory {
    pub id: String,
    pub name: String,
    pub color_rgba: [u8; 4],
    pub samples: Vec<(f64, Vec3)>,
    pub point_pixel_size: f64,
    pub path_width: f64,
}

impl Trajectory {
    pub fn new(id: impl Into<String>, name: impl Into<String>, color_rgba: [u8; 4]) -> Self {
        Self {
            id: id.into(),
            name: name.into(),
            color_rgba,
            samples: Vec::new(),
            point_pixel_size: 8.0,
            path_width: 2.0,
        }
    }

    pub fn push(&mut self, t_s: f64, position_ecef_m: Vec3) {
        self.samples.push((t_s, position_ecef_m));
    }

    fn to_packet(&self, epoch_iso8601: &str, interval_iso8601: &str) -> Value {
        let mut cartesian = Vec::with_capacity(self.samples.len() * 4);
        for (t_s, position) in &self.samples {
            cartesian.push(json!(t_s));
            cartesian.push(json!(position.x));
            cartesian.push(json!(position.y));
            cartesian.push(json!(position.z));
        }

        json!({
            "id": self.id,
            "name": self.name,
            "availability": interval_iso8601,
            "position": {
                "epoch": epoch_iso8601,
                "interpolationAlgorithm": "LAGRANGE",
                "interpolationDegree": 5,
                "referenceFrame": "FIXED",
                "cartesian": cartesian
            },
            "point": {
                "pixelSize": self.point_pixel_size,
                "color": { "rgba": self.color_rgba },
                "outlineColor": { "rgba": [255, 255, 255, 255] },
                "outlineWidth": 1
            },
            "path": {
                "material": {
                    "solidColor": { "color": { "rgba": self.color_rgba } }
                },
                "width": self.path_width,
                "leadTime": 0,
                "trailTime": 3600
            },
            "label": {
                "text": self.name,
                "font": "12pt sans-serif",
                "fillColor": { "rgba": [255, 255, 255, 255] },
                "outlineColor": { "rgba": [0, 0, 0, 255] },
                "outlineWidth": 2,
                "style": "FILL_AND_OUTLINE",
                "pixelOffset": { "cartesian2": [10, -10] }
            }
        })
    }
}

pub fn build_czml(
    epoch_iso8601: &str,
    start_iso8601: &str,
    stop_iso8601: &str,
    trajectories: &[Trajectory],
) -> Value {
    let interval = format!("{start_iso8601}/{stop_iso8601}");
    let mut packets = vec![json!({
        "id": "document",
        "name": "gps-rust-sim",
        "version": "1.0",
        "clock": {
            "interval": interval,
            "currentTime": start_iso8601,
            "multiplier": 60,
            "range": "LOOP_STOP",
            "step": "SYSTEM_CLOCK_MULTIPLIER"
        }
    })];

    for trajectory in trajectories {
        packets.push(trajectory.to_packet(epoch_iso8601, &interval));
    }
    Value::Array(packets)
}

pub fn to_pretty_string(czml: &Value) -> Result<String, serde_json::Error> {
    serde_json::to_string_pretty(czml)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn builds_document_and_entity_packets() {
        let mut trajectory = Trajectory::new("receiver-truth", "Receiver truth", [0, 255, 0, 255]);
        trajectory.push(0.0, Vec3::new(1.0, 2.0, 3.0));
        trajectory.push(60.0, Vec3::new(4.0, 5.0, 6.0));

        let czml = build_czml(
            "2027-01-01T00:00:00Z",
            "2027-01-01T00:00:00Z",
            "2027-01-01T01:00:00Z",
            &[trajectory],
        );
        let packets = czml.as_array().unwrap();
        assert_eq!(packets.len(), 2);
        assert_eq!(packets[0]["id"], "document");
        assert_eq!(packets[1]["position"]["referenceFrame"], "FIXED");
        assert_eq!(
            packets[1]["position"]["cartesian"]
                .as_array()
                .unwrap()
                .len(),
            8
        );
    }
}
