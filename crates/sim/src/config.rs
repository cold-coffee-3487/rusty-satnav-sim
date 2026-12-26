//! Parse a gpssim TOML configuration file
//! Stores receiver truth location, and czml output file path.

use serde::Deserialize;
use std::{
    fs,
    path::{Path, PathBuf},
};

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AppConfig {
    pub title: String,
    pub receiver: ReceiverConfig,
    pub data: DataConfig,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ReceiverConfig {
    pub latitude_deg: f64,
    pub longitude_deg: f64,
    pub height_m: f64,
}

#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DataConfig {
    pub data_path: PathBuf,
}

impl AppConfig {
    pub fn load(path: &Path) -> Result<Self, Box<dyn std::error::Error>> {
        let text = fs::read_to_string(path)
            .map_err(|e| format!("could not read {}: {e}", path.display()))?;

        let config: Self = toml::from_str(&text)
            .map_err(|e| format!("could not parse {}: {e}", path.display()))?;

        config.validate()?;
        Ok(config)
    }

    fn validate(&self) -> Result<(), Box<dyn std::error::Error>> {
        let receiver = &self.receiver;

        if !(-90.0..=90.0).contains(&receiver.latitude_deg) {
            return Err(format!(
                "receiver.latitude_deg must be between -90 and 90, got {}",
                receiver.latitude_deg
            )
            .into());
        }

        if !(-180.0..=180.0).contains(&receiver.longitude_deg) {
            return Err(format!(
                "receiver.longitude_deg must be between -180 and 180, got {}",
                receiver.longitude_deg
            )
            .into());
        }

        if !receiver.height_m.is_finite() {
            return Err("receiver.height_m must be finite".into());
        }

        Ok(())
    }
}
