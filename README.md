# rusty-satnav-sim

A GPS/GNSS simulation in Rust: synthetic constellation truth,
coordinate-frame transformations, pseudorange/Doppler observables, L1 C/A signal
generation, weighted least squares, an extended Kalman filter, truth-vs-estimate
error metrics, and CesiumJS/CZML visualization.

This is a learning project. The code favors explicit frames, units, and time
conventions over hiding the navigation math inside a large framework.

All of the initial code was built using AI. I am now going through and documenting
technical details (also a good learning exercise in itself).

## Quick start

1) Ensure the TOML config file "sim_config.toml" is in the cargo run execution folder.
2) Ensure the directory exits for writing the Cesium czml file. Path is specified in sim_config.toml.

```bash
cargo test --workspace
cargo run -p gpssim-sim --release
```

The generates observations from the receiver location defined in sim_config.toml, 
for a 24-satellite GPS-like Walker constellation, solves an epoch position/clock state
with weighted least squares, and prints truth-vs-estimate error.

To view CZML, serve the project directory over HTTP and open `web/index.html`:

```bash
python3 -m http.server 8000
# then open http://localhost:8000/web/
```

CesiumJS is loaded from the Cesium CDN. The page attempts to load
`../data/demo.czml`; generate it first with the command above.

## Workspace layout

| Crate | Responsibility |
|---|---|
| `gnss-core` | Constants, vectors, frame-tagged states, ECI/ECEF/geodetic/ENU transforms |
| `constellation` | Keplerian elements and a synthetic Walker constellation |
| `observables` | Light-time iteration, visibility, pseudorange, Doppler/range-rate |
| `signal` | GPS L1 C/A Gold codes and simplified baseband I/Q generation |
| `nav` | Weighted least squares, EKF, and error metrics |
| `czml-export` | Cesium CZML generation from sampled trajectories |
| `sim` | Command-line demo tying the pieces together |

See [`docs/DESIGN.md`](docs/DESIGN.md) for architecture, conventions, library
choices, and the staged roadmap.

## Status

Initial scaffold with working core math and tests. It is not a receiver yet:
acquisition/tracking, navigation-message decoding, real broadcast ephemerides,
atmospheric models, and Monte Carlo analysis are roadmap items.
