# Design: Rust GPS signal and navigation simulation

## Purpose

Build a small, understandable GPS/GNSS simulation in Rust as a hobby project:

1. Generate satellite truth in an inertial frame.
2. Transform states among ECI, ECEF, geodetic, and local ENU coordinates.
3. Generate synthetic coded signals and/or navigation observables with correct
   light-time delays.
4. Estimate receiver position, velocity, and clock state.
5. Compare estimate with truth over time.
6. Visualize truth, estimate, satellites, and line-of-sight geometry in CesiumJS.

No deadline. The project should remain useful in small increments: every stage
should compile, have tests, and produce something inspectable.

## Guiding principles

- **Frames are explicit.** Types and names distinguish ECI from ECEF. A bare
  `position` is acceptable only inside a local calculation whose frame is obvious.
- **SI units internally.** Meters, seconds, radians. Kilometers and degrees are
  display/input conveniences only.
- **Truth and estimate are separate.** Truth generation may use exact satellite
  states and known receiver motion. Estimation receives measurements and an
  ephemeris interface, not direct access to receiver truth.
- **Observables before samples.** Pseudorange/Doppler simulation comes first so
  the navigation filter can be developed independently. Sample-level I/Q and a
  software receiver are later stages feeding the same measurement interface.
- **Deterministic tests.** Random processes take explicit seeds. Core geometry
  and signal-code tests use known values.
- **Library boundaries, not library lock-in.** External astrodynamics libraries
  can supply frames/ephemerides behind adapters; the simulation's own state and
  measurement types remain stable.

## Library strategy

### Frames, time, and ephemerides

The initial scaffold implements a deliberately simple Earth-rotation model:
ECI is treated as a J2000-like inertial frame and ECEF is obtained by rotating
about Z through GMST. That is enough to learn the structure and test the nav
math, but it is not a high-fidelity ICRF-to-ITRF transformation.

Planned high-fidelity adapter:

- **ANISE** for SPICE-style frame transformations and ephemeris kernels.
- **hifitime** for UTC/TAI/TT/TDB/GPS time conversions.
- **Nyx** if numerical propagation with gravity harmonics, third-body forces,
  drag, or solar radiation pressure becomes interesting.
- **lox-space** as an alternative orbit/constellation API; it is pre-1.0, so
  isolate it behind an adapter if adopted.
- **rinex** for real RINEX navigation/observation files in a later real-data mode.

Do not add all of these at once. First milestone: replace the simple GMST
rotation with an ANISE/hifitime-backed frame provider and compare outputs.

### Linear algebra and serialization

- `nalgebra` for fixed-size navigation state/covariance math.
- `serde`/`serde_json` for CZML and scenario/result files.
- Add `rand`/`rand_distr` only when stochastic error models are implemented;
  pass seeded RNGs explicitly.

## Coordinate and time conventions

Initial scaffold conventions:

- Simulation time `t_s` is seconds since a scenario epoch.
- `gmst0_rad` is GMST at the scenario epoch.
- ECI-to-ECEF position rotation is `Rz(GMST)`.
- ECEF velocity includes the transport term:
  `v_ecef = Rz(GMST) * v_eci - omega_e x r_ecef`.
- Geodetic coordinates use WGS84.
- ENU error is expressed at the truth receiver's geodetic location.
- Pseudorange is in meters; receiver clock state in the filter is `c * dt`
  in meters, and clock drift state is `c * dt_dot` in meters/second.
- Doppler sign: positive range-rate means the satellite is receding and the
  received carrier Doppler shift is negative.

These conventions must be revisited when ANISE frames replace the simple model.
In particular, “ECI” should become a named frame such as GCRF or EME2000, and
“ECEF” should become ITRF/WGS84 with Earth-orientation parameters.

## Architecture

```text
scenario/config
      |
      v
constellation truth ----> satellite states (ECI)
      |                         |
      |                         v
receiver truth ----------> observables / signal generation
                                |
                                v
                         measurements
                                |
                                v
                         WLS + EKF nav
                                |
              +-----------------+-----------------+
              v                                   v
       error metrics                       CZML export
                                                  |
                                                  v
                                              CesiumJS
```

### `gnss-core`

Constants, `Vec3`, frame-tagged position/velocity types, Earth rotation,
WGS84 geodetic conversion, and ENU basis.

Future: frame-provider trait backed by ANISE/hifitime.

### `constellation`

Keplerian elements, eccentric-anomaly solution, perifocal-to-ECI state
conversion, and a Walker constellation generator. Default demo constellation:
24 satellites, 6 planes, Walker phasing parameter 1, semimajor axis
26,560 km, inclination 55 degrees.

Future: J2 secular rates, numerical propagation, broadcast-ephemeris adapter,
SP3 precise-ephemeris adapter.

### `observables`

For each satellite/receiver pair:

1. Iterate light time `tau = |r_sat(t-tau) - r_rx(t)| / c`.
2. Compute geometric range and range-rate.
3. Add receiver/satellite clock terms.
4. Apply elevation mask using receiver-local ENU geometry.
5. Emit pseudorange, pseudorange-rate, Doppler, transmit time, and geometry.

Future error terms: satellite ephemeris error, satellite clock noise,
ionosphere, troposphere, multipath, receiver noise, and signal-specific biases.

### `signal`

GPS L1 C/A Gold-code generation for PRN 1-32 and a simplified complex-baseband
sample generator. The first version models code delay, carrier phase/Doppler,
data-bit sign, amplitude, and sample rate. It does not yet model front-end
filtering, quantization, AGC, or realistic \(C/N_0\) noise scaling.

Future: navigation message generation, multi-channel summation, noise,
multipath taps, IQ file output, acquisition, DLL/PLL tracking, bit sync, and
measurement extraction.

### `nav`

- Epoch weighted least squares for receiver ECI position and clock bias.
- Eight-state EKF: ECI position, ECI velocity, clock bias in meters, clock
  drift in meters/second.
- Sequential scalar pseudorange updates with Joseph covariance form.
- Error metrics in ECI/ECEF/ENU and clock error.

Future: Doppler updates, carrier phase, robust loss/gating, DOP, NIS/NEES,
smoother, Monte Carlo consistency analysis.

### `czml-export`

Builds CZML packets from sampled ECEF Cartesian trajectories. Cesium's fixed
frame is ECEF, so satellite and receiver samples are transformed before export.

Future: line-of-sight polylines, satellite labels, error exaggeration option,
sampled scalar properties for error/DOP, and a small static Cesium page.

### `sim`

Command-line scenario runner. Initial demo is intentionally hard-coded; move to
a TOML scenario file once parameters start multiplying.

## Measurement model

Pseudorange for satellite `i`:

```text
rho_i = |r_i(t - tau_i) - r_u(t)| + c*(dt_u - dt_i) + I_i + T_i + eps_i
tau_i = |r_i(t - tau_i) - r_u(t)| / c
```

Pseudorange-rate approximation:

```text
rho_dot_i = unit(r_i - r_u) dot (v_i - v_u) + c*(dt_dot_u - dt_dot_i)
```

Carrier Doppler:

```text
f_doppler_i = -rho_dot_geometric_i / lambda_L1
```

The exact split between geometric range-rate, clock drift, ionospheric rate,
and tropospheric rate should be documented as those terms are added.

## Signal model

Simplified complex baseband for one channel:

```text
s(t) = A * D(t - tau) * C(t - tau) *
       exp(j*(2*pi*f_if*t - 2*pi*f_L1*tau + phi)) + n(t)
```

Sign conventions must be tested against acquisition/tracking code when that is
written. The code phase is derived from transmit time; carrier phase is derived
from range. Do not independently invent code and carrier delays.

## Roadmap

### Milestone 1 — scaffold (this version)

- Workspace and crate boundaries.
- ECI/ECEF/geodetic transforms.
- Walker constellation and Kepler propagation.
- Light-time pseudorange/Doppler observables.
- WLS epoch solution.
- EKF skeleton with pseudorange updates.
- C/A code generation.
- CZML export and Cesium page.
- Demo binary and tests.

### Milestone 2 — time history and filter tuning

- Multi-epoch simulation loop.
- Moving receiver trajectory.
- Measurement noise with seeded RNG.
- Doppler EKF updates.
- CSV/JSON result history.
- ENU error plots or summary statistics.
- DOP and satellite-count history.

### Milestone 3 — frames/time fidelity

- ANISE + hifitime adapter.
- Named GCRF/EME2000 and ITRF frames.
- Earth orientation parameters.
- GPS week/TOW handling.
- Compare simple GMST model against ANISE.

### Milestone 4 — signal generation

- Multi-PRN I/Q summation.
- Navigation bits and subframe timing.
- \(C/N_0\)-based noise.
- IQ file output.
- Optional multipath and interference.

### Milestone 5 — software receiver

- FFT acquisition over code phase and Doppler.
- DLL/PLL or FLL/PLL tracking.
- Bit synchronization and nav decoding.
- Pseudorange extraction from code phase and transmit time.
- Feed receiver measurements into existing nav filter.

### Milestone 6 — real ephemeris/data

- RINEX broadcast ephemeris input.
- Satellite clock correction and relativistic correction.
- Ionosphere/troposphere models.
- Compare synthetic truth, broadcast ephemeris, and SP3 precise products.

## Open decisions

- ANISE versus Lox as the first external astrodynamics dependency.
- Whether receiver truth remains ECI-native or is defined by a geodetic
  trajectory and transformed to ECI each epoch.
- Scenario file format: TOML is the likely choice.
- Whether Cesium remains a static page or becomes a small Vite/TypeScript app.
- How much navigation-message fidelity is worthwhile before acquisition/tracking.
