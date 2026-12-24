use gpssim_constellation::WalkerConfig;
use gpssim_czml_export::{build_czml, to_pretty_string, Trajectory};
use gpssim_gnss_core::{geodetic_to_ecef, EarthRotation, Geodetic, StateEcef, Vec3, VelocityEcef};
use gpssim_nav::{position_error_metrics, solve_wls};
use gpssim_observables::{generate_observations, ObservationConfig, ReceiverTruth};
use std::env;
use std::fs;
use std::path::PathBuf;
use std::process::ExitCode;

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}

fn run() -> Result<(), Box<dyn std::error::Error>> {
    let czml_path = parse_czml_path(env::args().skip(1))?;

    // Scenario epoch is abstract simulation time t=0. The GMST value is a
    // placeholder until an ANISE/hifitime frame provider supplies real Earth
    // orientation for a named UTC epoch.
    let earth = EarthRotation::new(1.0);
    let receiver_geodetic = Geodetic::from_degrees(39.7294, -84.1133, 250.0);
    let receiver_ecef = geodetic_to_ecef(receiver_geodetic);
    let receiver_state_eci = earth.ecef_to_eci_state(
        StateEcef {
            position: receiver_ecef,
            velocity: VelocityEcef(Vec3::ZERO),
        },
        0.0,
    );
    let receiver = ReceiverTruth {
        state_eci: receiver_state_eci,
        clock_bias_s: 2.0e-6,
        clock_drift_s_per_s: 1.0e-9,
    };

    let satellites = WalkerConfig::gps_like().build();
    let observations = generate_observations(
        &satellites,
        receiver,
        earth,
        0.0,
        ObservationConfig::default(),
    );

    println!("GPS Rust simulation demo");
    println!("Receiver: Beavercreek, Ohio (truth)");
    println!("Visible satellites: {}", observations.len());
    println!();
    println!(" PRN   Elev(deg)   Azim(deg)   Pseudorange(km)   Doppler(Hz)");
    for observation in &observations {
        println!(
            "{:>4} {:>11.2} {:>11.2} {:>17.3} {:>13.1}",
            observation.prn,
            observation.elevation_rad.to_degrees(),
            observation.azimuth_rad.to_degrees(),
            observation.pseudorange_m / 1000.0,
            observation.doppler_hz,
        );
    }

    let initial_position = receiver.state_eci.position.0 + Vec3::new(1000.0, -500.0, 250.0);
    let solution = solve_wls(&observations, initial_position, 0.0, 3.0)
        .map_err(|error| format!("WLS failed: {error:?}"))?;
    let metrics = position_error_metrics(
        receiver.state_eci.position.0,
        solution.position_eci_m,
        earth,
        0.0,
    );

    println!();
    println!("WLS iterations: {}", solution.iterations);
    println!("Estimated clock bias: {:.3} m", solution.clock_bias_m);
    println!(
        "ENU error (m): E={:.6} N={:.6} U={:.6}",
        metrics.enu_error_m.x, metrics.enu_error_m.y, metrics.enu_error_m.z
    );
    println!("3D error: {:.6} m", metrics.three_dimensional_error_m);

    if let Some(path) = czml_path {
        let czml = demo_czml(&satellites, receiver, solution.position_eci_m, earth);
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                fs::create_dir_all(parent)?;
            }
        }
        fs::write(&path, to_pretty_string(&czml)?)?;
        println!("Wrote CZML to {}", path.display());
    }

    Ok(())
}

fn parse_czml_path(
    mut args: impl Iterator<Item = String>,
) -> Result<Option<PathBuf>, Box<dyn std::error::Error>> {
    let mut czml_path = None;
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--czml" => {
                let Some(path) = args.next() else {
                    return Err("--czml requires a path".into());
                };
                czml_path = Some(PathBuf::from(path));
            }
            "--help" | "-h" => {
                println!("Usage: gpssim-sim [--czml PATH]");
                std::process::exit(0);
            }
            other => return Err(format!("unknown argument: {other}").into()),
        }
    }
    Ok(czml_path)
}

fn demo_czml(
    satellites: &[gpssim_constellation::Satellite],
    receiver: ReceiverTruth,
    estimate_position_eci_m: Vec3,
    earth: EarthRotation,
) -> serde_json::Value {
    let duration_s = 3600.0;
    let step_s = 60.0;
    let mut trajectories = Vec::new();

    for satellite in satellites {
        let mut trajectory = Trajectory::new(
            format!("satellite-{:02}", satellite.prn),
            format!("PRN {:02}", satellite.prn),
            [80, 160, 255, 255],
        );
        trajectory.point_pixel_size = 6.0;
        trajectory.path_width = 1.0;
        let mut t_s = 0.0;
        while t_s <= duration_s {
            let state_eci = satellite.state_at(t_s);
            let state_ecef = earth.eci_to_ecef_state(state_eci, t_s);
            trajectory.push(t_s, state_ecef.position.0);
            t_s += step_s;
        }
        trajectories.push(trajectory);
    }

    // Receiver truth is fixed in ECEF in this demo. The estimate is a single
    // epoch solution, repeated over the display interval until the multi-epoch
    // simulation loop is implemented.
    let truth_ecef = earth
        .eci_to_ecef_position(receiver.state_eci.position, 0.0)
        .0;
    let estimate_ecef = earth
        .eci_to_ecef_position(gpssim_gnss_core::PositionEci(estimate_position_eci_m), 0.0)
        .0;

    let mut truth = Trajectory::new("receiver-truth", "Receiver truth", [0, 255, 0, 255]);
    truth.push(0.0, truth_ecef);
    truth.push(duration_s, truth_ecef);
    trajectories.push(truth);

    let mut estimate =
        Trajectory::new("receiver-estimate", "Receiver estimate", [255, 80, 80, 255]);
    estimate.push(0.0, estimate_ecef);
    estimate.push(duration_s, estimate_ecef);
    trajectories.push(estimate);

    build_czml(
        "2027-01-01T00:00:00Z",
        "2027-01-01T00:00:00Z",
        "2027-01-01T01:00:00Z",
        &trajectories,
    )
}
