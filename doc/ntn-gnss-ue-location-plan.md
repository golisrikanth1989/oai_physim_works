# Plan: GNSS-based UE position for NTN

## Background

For NTN, the UE pre-compensates timing advance and Doppler from the SIB19 ephemeris and its own position
([`apply_ntn_timing_advance_and_doppler()`](../openair1/PHY/NR_UE_TRANSPORT/nr_ntn_l1.c)):

- service-link TA: `N_UE_TA_adj = 2·|pos_ue − pos_sat| / c`, added to the SIB19 common TA terms
- DL/UL Doppler: satellite velocity projected on the satellite→UE direction

L1 calls this every subframe for the TX subframe `abs_subframe_tx`, propagating the satellite from the SIB19 epoch to
that subframe.

Today the UE position is static. L1 calls `get_position_coordinates()`
([`executables/position_interface.c`](../executables/position_interface.c)), which reads the `position0` section
(ECEF, metres) from the config file on every call. The defaults are all-zero (Earth's centre) when the section is missing.
The shipped configs use `(0, 0, 6377900)`, matching the position hardcoded in the rfsim LEO channel model
([`apply_channelmod.c`](../radio/rfsimulator/apply_channelmod.c)).

### Target scenario: UE in LEO, gNB on the ground

The rfsim `SAT_LEO_REGEN` model puts the gNB on the satellite and the UE at the North Pole. We swap the roles: the
**UE is on a LEO orbit** and the **gNB is static on the ground**. SIB19 then carries the gNB's fixed ECEF position
with zero velocity, and all the motion is in the UE position. A static ground UE must keep working as well.

Magnitudes at 2.488 GHz DL and 7.5 km/s orbital speed:

- TA rate up to `2·7.5 km/s / c ≈ 50 µs/s`, about 384 samples/s at 7.68 Msps
- Doppler up to about ±60 kHz, at about 8.3 Hz per m/s of radial speed
- 1 ms of timing error on the UE position is 7.5 m along the orbit, about 50 ns of TA

### Issues with the current approach

- no way to use a real or emulated GNSS receiver
- **L1 ignores UE velocity.** Doppler uses only `vel_sat`. With the gNB as the "satellite" (velocity 0), the UE takes
  the linear branch in [`config_ue.c`](../openair2/LAYER2/NR_MAC_UE/config_ue.c) and computes zero DL/UL Doppler.
- **The UE position isn't tied to a time.** The satellite is propagated to the TX subframe, but the UE position is
  whatever was last read. For a moving UE it must also be evaluated at the TX instant.
- **No time base.** Nothing maps `abs_subframe_tx` (SFN timeline) to the time scale of the position fixes.
- layering: L1 calls into `executables/`, and nFAPI/MAC headers include `executables/position_interface.h` for the `position_t` type
- `config_get()` runs on every TA/Doppler update, in the PHY path

## Goal

Replace the static lookup with a cross-layer UE location service that delivers time-tagged position and velocity, and
let L1 project the UE state to each UL transmit instant. Validate the UE-in-orbit case in rfsim first, then in the lab
with the channel emulator. Ground receivers via gpsd stay supported. Each phase can be merged on its own, and current
behaviour stays the default throughout.

## Design decisions

- **Cross-layer service, not protocol data.** UE position is an implementation input with several consumers: L1
  (TA/Doppler), RRC in later releases (GNSS validity, location reporting, D1 events, location-based CHO), and possibly
  the radio library (GPSDO). It lives in `common/` and each layer queries it, instead of RRC/MAC forwarding it through
  FAPI config at 1–10 Hz.
- **Time-tagged fixes, evaluated at a target time.** Each fix carries the time it was measured, in the source's time
  scale. Readers ask for the state at a target time, and the service projects the last fix to it. The UL transmit
  instant is the target time for L1.
- **Non-blocking reads in the PHY path.** A low-priority updater thread writes a seqlock-protected cache; real-time
  readers never block, which avoids priority inversion on machines with few cores. The thread is blocked on a
  socket nearly all the time, so its CPU cost is negligible.
- **Two input paths.** Orbit sources (rfsim, lab emulator bridge) deliver ECEF position, velocity and measurement time
  directly. NMEA is too coarse for 7.5 km/s: time is stamped in 10 ms steps (75 m along the orbit), RMC has only 2D
  speed and course, and gpsd works out vertical velocity from altitude differences. Real ground receivers, and
  gpsfake in CI, go through gpsd.
- **Software time base (Option A).** The host clock is disciplined by chrony, and the SDR's sample counter is mapped
  to host time by measuring their offset continuously. This needs no PPS input on the UE radio (the B205mini has a
  single reference input, used for 10 MHz). The ~1 ms accuracy needed is easy to reach this way.

## Phases

### Phase 0: Refactor with no behaviour change

- New library `common/utils/ue_location/`, added via `add_subdirectory` in
  [`common/utils/CMakeLists.txt`](../common/utils/CMakeLists.txt).
- Move `position_t` (and add `velocity_t`) to a small common header. Switch
  [`fapi_nr_ue_interface.h`](../nfapi/open-nFAPI/nfapi/public_inc/fapi_nr_ue_interface.h) and
  [`mac_defs.h`](../openair2/LAYER2/NR_MAC_UE/mac_defs.h) to it, removing the `executables/` include.
- Read `position0` once at init into a cache. Keep `get_position_coordinates()` as a thin wrapper for now, so
  `nr_ntn_l1.c` is unchanged.
- Add `ue_location_set_position(mod_id, &pos)` so other threads (telnet) can replace the position at runtime. A mutex
  around the 24-byte copy keeps readers from seeing a mix of old and new coordinates; Phase 1 replaces it with the
  seqlock behind the same API.
- Drop `executables/position_interface.c` from the `nr-uesoftmodem` sources in [`CMakeLists.txt`](../CMakeLists.txt)
  and link the new library.

**Done when:** the rfsim LEO run gives TA/Doppler log lines identical to the current branch, and the `nr_*sim`
simulators build.

### Phase 1: Core location service

- API: `ue_location_get(mod_id, t_target, ue_fix_t *fix)`. `t_target` is in the service's time scale (host UTC on
  hardware, simulated seconds in rfsim). `ue_fix_t` holds ECEF position and velocity at `t_target`, the measurement
  time of the underlying fix, `valid`, fix mode, number of satellites, estimated error and source.
- Projection from the fix's measurement time `t_fix` to `t_target`, chosen by a motion model:
  - `static`: position held, velocity 0 (current behaviour)
  - `linear`: `r + v·Δt`, for ground vehicles
  - `orbit`: `r + v·Δt + ½·a·Δt²` with two-body gravity `a = −μ·r/|r|³`, plus the Coriolis and centrifugal terms of
    the rotating ECEF frame (Earth rotation is a parameter, 0 for rfsim's non-rotating Earth). Gravity must not be
    applied to a ground UE.

  Linear-only projection of an orbit is off by `½·8.2 m/s²·Δt²`: 4 m after 1 s, 100 m after 5 s.
- Lock-free seqlock cache: one writer, non-blocking real-time readers. Use atomic loads/stores for the payload so
  TSan understands it.
- WGS-84 geodetic ↔ ECEF conversion.
- Staleness check: `t_target − t_fix` against `max_age_ms`. With an orbit model the limit follows from the projection
  error budget (a few seconds), not a fixed 2 s. Injectable clock, needed for rfsim sim-time and for tests.
- Config, backward compatible (a `position0` section alone still means static):

  ```
  location0 = {
    source       = "static";   # "static" | "rfsim" | "ecef_udp" | "gpsd"
    motion_model = "static";   # "static" | "linear" | "orbit"
    host         = "127.0.0.1";
    port         = 2947;
    max_age_ms   = 2000;
    stale_policy = "hold";     # "hold" | "block_ul"
  };
  ```

  For a moving UE, `hold` keeps projecting the last fix until `max_age_ms`; past it, only `block_ul` is safe.
- Point the `get_position_coordinates()` wrapper at the service, so L1 consumes it from this phase on.

**Tests** (ctest, `common/utils/ue_location/tests`):

- geodetic → ECEF reference points, plus round trips:
  - (0°, 0°, 0 m) → (6378137, 0, 0)
  - (90°N, 0 m) → (0, 0, 6356752.314)
  - lab site
- projection: propagate a circular orbit with each model and compare against the analytic orbit at Δt = 0.1, 1, 5 s
- seqlock stress test under TSan: the writer stores X = Y = Z = k, the reader asserts all three are equal
- staleness transitions with a fake clock

### Phase 2: L1 for a moving UE

- **Evaluate the UE at the TX instant.** In `apply_ntn_timing_advance_and_doppler()`, convert `abs_subframe_tx` to a
  time `t_tx` in the service's time scale and call `ue_location_get(mod_id, t_tx, &fix)`. `t_tx` is the TX sample
  timestamp of that subframe, from the current slot's `rx_timestamp`, the slot distance and the previous TA (same
  formula as the `writeTimestamp` in [`nr-ue.c`](../executables/nr-ue.c)), converted by the time base. In rfsim the
  time base is `timestamp / fs`; on hardware it comes from Phase 6. The satellite propagation stays on the SFN
  timeline (`ms_since_epoch`), as today. The circular dependency on TA is negligible: TA changes by microseconds, so
  the UE moves only centimetres in that time.
- **Use relative velocity in the Doppler.** With `û` the satellite→UE unit vector:

  ```
  DL: Δf = f_DL · (v_sat − v_ue)·û / (c − v_sat·û)
  UL: Δf = f_UL · (v_sat − v_ue)·û / (c + v_ue·û)
  ```

  With `v_ue = 0` these reduce to the current formulas.
- **Startup.** `--gnss-wait-fix <s>`: before RA, wait for a valid fix and exit with an error on timeout, instead of
  running with a (0, 0, 0) position (TA ≈ 46 ms). Cell search doesn't need the position, so don't gate it.
- **Stale policy.** `hold` logs a warning; `block_ul` suppresses UL until a fresh fix arrives.
- Keep `cell_specific_k_offset > 0` in the gNB config. With `k_offset = 0`, L1 takes the terrestrial path and sets
  TA and Doppler to zero.
- Log `t_tx`, distance, radial speed, TA and Doppler as doubles at 1 Hz. TA logged in integer samples (130 ns ≈ 20 m
  of distance) is too coarse to verify metre-level position errors.
- Validate the Doppler with a `--cont-fo-comp` mode that doesn't add the measured "feeder" term. With
  `--cont-fo-comp 2`, a wrong `dl_Doppler_shift` shows up in the measured frequency offset and is fed back into UL,
  which can hide a Doppler bug.

**Known residual (also present today):** `2·d/c` evaluates both directions at one instant. Motion during the DL and UL
legs adds an error of about `ḋ·d/c`, around 1 sample at long slant range. Keep it in mind when reading residuals.

### Phase 3: rfsim with the UE in orbit

- New option in [`apply_channelmod.c`](../radio/rfsimulator/apply_channelmod.c) that assigns the orbit to the UE and
  fixes the gNB at the pole, with no feeder link. Generalize the channel Doppler to the relative-velocity formulas
  from Phase 2. Move the trajectory into `ue_trajectory(t)` with `t` derived from `TS`; both the gNB process (UL
  channel) and the UE process (DL channel) read the same trajectory config, so they stay consistent without IPC.
- SIB19: publish the gNB's static ECEF position with velocity 0 and no common TA, instead of the moving satellite
  pushed every frame today.
- `source = "rfsim"`: the UE process evaluates `ue_trajectory(t)` directly in sim time. No gpsd or NMEA, so no wall
  clock pacing problems. Coordinates are in rfsim's spherical-Earth frame (radius 6377900 m), passed as ECEF without
  WGS-84 conversion. Options to inject a position offset, noise, fix latency and a 1 Hz update rate, to exercise the
  projection.
- **Oracle:** delay and Doppler in `SAT_LEO_REGEN` depend only on relative geometry. The UE-computed TA and Doppler
  in the swapped run must match the channel-applied delay and Doppler each second, and today's regen run, up to
  second-order (v/c)² terms. The gNB TA commands should stay near zero and PRACH should report a distance near 0.

**Error-injection sweep:** position offset 10 m / 100 m / 1 km / 10 km; uncompensated fix latency 0 / 10 / 100 ms;
1 Hz fixes with and without projection; velocity error. Record gNB TA commands and UE frequency residual against each
error. This gives a measured sensitivity curve.

### Phase 4: Observability

- Telnet command `ue_location show`, next to
  [`telnetsrv_ciUE.c`](../common/utils/telnetsrv/telnetsrv_ciUE.c):

  ```
  source=ecef_udp model=orbit mode=3D age_ms=420 updates=1834 time_offset_us=+812.4 jitter_us=37
  ecef=4086711.2,439234.5,4866812.9  vel=-512.3,7480.1,61.8  lla=49.6116,6.1319,550310.0
  ```

- INFO logs on state changes only (no fix → valid → stale), not on every fix.

**Parallel track, can start right after Phase 0:** telnet `ue_location set <x> <y> <z> [UE_ID]` and a first
`ue_location show [UE_ID]` in `telnetsrv_ciUE.c`, using `ue_location_set_position()`. It's a test source for
injecting position errors and doing the A→B jump check on hardware without the emulator. Test in rfsim LEO: moving
the UE 1 km along the line of sight must shift TA by about 6.7 µs (≈ 51 samples at 7.68 Msps). Phase 1 extends the
setter to velocity and fix time, and Phase 4 extends `show`, without changing the telnet commands.

### Phase 5: Input backends

**5a. ECEF over UDP (orbit, emulator).** `source = "ecef_udp"`: one datagram per fix with measurement time (UTC
seconds, µs resolution), ECEF position, ECEF velocity and a valid flag. Used by the lab bridge.

**5b. gpsd (ground receivers).**

- Optional build flag `ENABLE_GPSD` (pkg-config `libgps`). Without it, `gpsd` isn't available.
- Updater thread:
  - `SCHED_OTHER`, not pinned to PHY cores
  - reconnects after a gpsd restart
  - reads TPV reports
  - uses **`altHAE`** (ellipsoidal height) for ECEF, never `altMSL`
  - stores fix mode, measurement time and estimated position error (`eph`)
- Real receivers stop reporting above 18 km or 515 m/s (COCOM limits), so this path is for ground UEs only.

**Tests:** gpsfake replays of fixed tracks (static point, A→B jump, drift, fix loss, gpsd restart while running).
Check that the cache follows each track within the expected delay.

**Ground-UE regression in rfsim:** `pole.nmea` at rfsim's hardcoded ground position (latitude 90°N, any longitude,
ellipsoidal height 21147.686 m = 6377900 − 6356752.314, geoid separation written explicitly as `0.0` so that
`altHAE == altMSL`). Replay with `gpsfake -q -c 0.5 -P 2947 pole.nmea` against the unswapped LEO model; TA/Doppler
must match the `position0` baseline.

### Phase 6: Time base for hardware (Option A)

- **Host clock:** disciplined by chrony, from NTP or better from a GPS PPS into the host (serial DCD, or a NIC with
  PPS input). The service time scale is `CLOCK_REALTIME` (UTC), the same scale as the fix timestamps.
- **SDR reference:** 10 MHz from the GPS-disciplined reference into the B205mini's reference input
  (`clock_source = external`), so the sample clock can't drift relative to true time. No PPS needed.
- **Offset estimate:** on each `nrue_ru_read()`, pair the host time when the read returns with the end-of-buffer
  sample timestamp: `offset = t_host − (rx_timestamp + n)/fs`. USB transfer only ever adds delay, so a running minimum
  over a few seconds gives the offset to about 100 µs. Without the 10 MHz reference, fit a slope too: the ±2 ppm TCXO
  drifts by up to ~7 ms per hour. Re-estimate after resync or timestamp jumps.
- **Conversion:** `t_tx = writeTimestamp/fs + offset`. In rfsim the offset is 0 and the sample counter is the clock.

| Time-base error | Position error at 7.5 km/s | TA error (≈ 7.68 Msps) |
|---|---|---|
| 10 ms | 75 m | 0.5 µs, ~4 samples |
| 1 ms | 7.5 m | 50 ns, ~0.4 samples |
| 100 µs | 0.75 m | 5 ns, negligible |

**Done when:** the offset estimate is stable to under 100 µs over an hour, checked against a PPS-synced X300
(`time_source = external`) or a loopback measurement.

### Phase 7: Lab with the channel emulator

```
emulator --telnet--> bridge.py --ECEF/UDP--> UE location service
```

- `bridge.py` polls the emulator for the UE position and velocity and sends ECEF fixes. On errors it sends an
  explicit invalid fix instead of repeating the last one.
- **Fixes carry the emulator's scenario time, not the bridge's receive time.** Telnet latency would otherwise go
  straight into the position: 10 ms of jitter is about 4 samples of TA. Best: the emulator locks to the same 10 MHz
  and either reports positions with its own timestamp, or starts the trajectory at a known UTC time so the bridge can
  evaluate it for any time itself.
- The gNB broadcasts its own static ECEF position in SIB19, consistent with the emulator scenario frame, with
  `k_offset > 0`.
- Pre-flight script, run before every orbit scenario; it aborts on failure:
  1. Check the time base: `time_offset_us` estimate converged, jitter under 100 µs, host clock synced.
  2. Start the trajectory. Check that `ue_location show`, at matching timestamps, tracks the emulator's truth within
     tolerance.
  3. Check that `updates` keeps increasing and `age_ms` stays bounded for N seconds.
  4. Optional: cut the feed and check the fix goes stale and UL is blocked within the validity window.
- During passes, log the UE-computed TA/Doppler alongside the emulator's applied delay/Doppler and the gNB TA
  commands. Residual TA drift points to a position, time-base or ephemeris mismatch.

**Reference clock:** the 10 MHz must come from a real ground GPS receiver with a sky antenna, not a receiver fed the
simulated orbit; that one would stop at the COCOM limits and its time would follow the scenario. If the gNB, UE and
emulator share this reference, the gNB–UE oscillator offset is zero, so any measured CFO is pure Doppler.

### Deferred

- **Option B time base:** derive absolute time from the DL frame timing (gNB SFN aligned to GPS time, or SIB9 UTC),
  subtracting the one-way delay from geometry. Needs no time hardware on the UE.
- UHD GPSDO backend: needs a hook in the `openair0_device` API, or run gpsd on the GPSDO serial port instead.
- RRC consumers: Rel-17 GNSS validity / UL sync validity, Rel-18 location reporting and D1 measurement events.

## Suggested order

0 → 1 → 2 → 3 → 4 → 5 → 6 → 7

Phase 3 is the first end-to-end proof of the UE-in-orbit case and can run in CI. Phase 7 needs the bench.

## Open questions

1. What are the emulator's telnet commands and reply format? Does it report ECEF position and velocity, can it stamp
   positions with its scenario time, and can it lock to 10 MHz / start a trajectory at a given UTC time?
2. Does the B205mini lock to 10 MHz with `clock_source = external` in our UHD version, and which GPS-disciplined
   reference feeds it?
3. Default stale policy for a ground UE: hold the last fix, or block UL? (A UE in orbit must block UL.)
4. Initial DL acquisition: before SIB19 the UE doesn't know the gNB position, so cell search sees up to ±60 kHz CFO.
   Is the `--initial-fo` search range enough, or should the gNB position be provisioned?
5. Is this headed upstream to OAI? That affects API naming, and whether Phase 0 should be a separate merge request.
