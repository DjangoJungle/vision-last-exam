# Blind 4D Sky-Camera Self-Calibration, Clock Synchronization & Unanchored Aviation Contrail Attribution

## Context

Commercial aircraft transiting cold, ice-supersaturated upper-tropospheric air generate visible linear condensation trails (contrails), whereas aircraft cruising through drier air masses leave no trail. You are given a 2-hour whole-sky time-lapse recording from an **uncalibrated** fixed zenith-pointing ground camera together with two anonymized ADS-B radar trajectory files containing spherical viewing angles (`radar_azimuth_deg`, `zenith_deg`) and **no pixel coordinates**:

1. **Anchored radar tracks** (`adsb_tracks.csv`): 35 flights recorded on an unsynchronized radar receiver clock with an unknown constant offset relative to the video timeline.
2. **Unanchored radar tracks** (`unanchored_tracks.csv`): 5 anonymous contrail-forming flights whose absolute timestamps were lost during logging — only elapsed seconds since each aircraft entered the radar sector (`rel_time_sec`, starting at `0.0`) are available.

## Input Files

1. `/workspace/assets/sky_timelapse.mp4`
   - Silent `1024 x 1024` RGB H.264 time-lapse video containing **240 frames** (`frame_idx = 0..239`), encoded at **10 fps** (`24.0 s`).
   - Each consecutive frame represents a real atmospheric observation interval of **30.0 seconds** (`t_video_sec = 30.0 * frame_idx`, spanning `0.0 s` to `7170.0 s`).
   - The camera's optical axis points near zenith at image center `(c_x, c_y) ≈ (512, 512)`. Sky directions `(radar_azimuth_deg, zenith_deg)` project into image coordinates via:
     $$x = c_x + r(\theta_{\text{zenith}}) \sin(\phi_{\text{radar}} + \phi_0), \qquad y = c_y - r(\theta_{\text{zenith}}) \cos(\phi_{\text{radar}} + \phi_0)$$
     where $\theta_{\text{zenith}}$ is zenith angle in radians, $\phi_{\text{radar}}$ is radar azimuth in radians, $\phi_0 \in [0^\circ, 360^\circ)$ is the unknown camera mounting azimuth offset (`camera_azimuth_offset_deg`), and the radial lens projection $r(\theta)$ belongs to one of four standard zenith-pointing camera models (unknown effective focal length $f > 0$ in pixels):
     - `"rectilinear"`: $r(\theta) = f \tan(\theta)$
     - `"equidistant"`: $r(\theta) = f \theta$
     - `"equisolid"`: $r(\theta) = 2 f \sin(\theta / 2)$
     - `"stereographic"`: $r(\theta) = 2 f \tan(\theta / 2)$

2. `/workspace/assets/adsb_tracks.csv`
   - Unsynchronized ADS-B radar observations for **35** anonymized commercial flights (`FL-01` through `FL-35`).
   - Columns: `flight_id`, `radar_time_sec`, `radar_azimuth_deg` (`[0, 360)`), `zenith_deg`, `altitude_ft`, `ground_speed_kt`.
   - The radar receiver clock has an unknown constant offset `clock_offset_sec` (`|clock_offset_sec| <= 300.0 s`) relative to the video clock:
     $$t_{\text{video\_sec}} = \text{radar\_time\_sec} + \text{clock\_offset\_sec}$$

3. `/workspace/assets/unanchored_tracks.csv`
   - Timestamp-stripped ADS-B trajectories for **5** contrail-forming flights (`ANON-01` through `ANON-05`) that each transit the sky once during the 2-hour recording.
   - Columns: `track_id`, `rel_time_sec` (starting at `0.0`), `radar_azimuth_deg`, `zenith_deg`, `altitude_ft`, `ground_speed_kt`.
   - Each track satisfies $t_{\text{video\_sec}} = \text{entry\_time\_sec} + \text{rel\_time\_sec}$ for an unknown true entry timestamp $\text{entry\_time\_sec} \in [0.0, 7170.0]$ seconds.

## Task Requirements

Jointly analyze `/workspace/assets/sky_timelapse.mp4`, `/workspace/assets/adsb_tracks.csv`, and `/workspace/assets/unanchored_tracks.csv` to recover the 4D camera-and-clock calibration, classify every anchored high-altitude flight, and localize every unanchored contrail-forming flight in absolute video time.

Compute and report:

1. `camera_projection_model`: the true radial projection family (`"rectilinear"`, `"equidistant"`, `"equisolid"`, or `"stereographic"`).
2. `camera_focal_length_px`: calibrated effective focal length $f$ in pixels under the identified projection model.
3. `camera_azimuth_offset_deg`: calibrated camera mounting azimuth offset $\phi_0 \in [0, 360)$ in degrees.
4. `clock_offset_sec`: calibrated radar-to-video clock offset in seconds (`t_video_sec = radar_time_sec + clock_offset_sec`).
5. `anchored_contrail_forming_flights`: sorted list of all `flight_id` values in `adsb_tracks.csv` that visibly generate a freshly formed linear contrail along their wake during transit.
6. `anchored_non_forming_high_altitude_flights`: sorted list of all `flight_id` values in `adsb_tracks.csv` whose median `altitude_ft` (across their rows in `adsb_tracks.csv`) is `>= 30000` ft, yet visibly produce **no** contrail.
7. `anchored_contrail_peak_frames`: JSON object mapping each `flight_id` in `anchored_contrail_forming_flights` to the integer video frame index (`0..239`) where that flight's own freshly formed contrail wake immediately behind the aircraft reaches peak visibility during transit.
8. `anchored_contrail_forming_mean_altitude_ft`: arithmetic mean of per-flight median `altitude_ft` (in feet, rounded to 1 decimal place) across all flights in `anchored_contrail_forming_flights`.
9. `unanchored_entry_time_sec`: JSON object mapping each `track_id` (`"ANON-01"` through `"ANON-05"`) to its recovered absolute video entry timestamp (`entry_time_sec`, in seconds, corresponding to `rel_time_sec = 0.0`).
10. `strongest_unanchored_track`: the single `track_id` in `unanchored_tracks.csv` whose freshly formed contrail wake exhibits the highest visual ridge contrast against clear blue sky.

## Output Format

Write valid JSON to `/workspace/answer.json` matching this exact schema (placeholder values only):

```json
{
  "camera_projection_model": "equidistant",
  "camera_focal_length_px": 180.0,
  "camera_azimuth_offset_deg": 45.0,
  "clock_offset_sec": 60.0,
  "anchored_contrail_forming_flights": ["FL-00", "FL-99"],
  "anchored_non_forming_high_altitude_flights": ["FL-98"],
  "anchored_contrail_peak_frames": {
    "FL-00": 100,
    "FL-99": 150
  },
  "anchored_contrail_forming_mean_altitude_ft": 35000.0,
  "unanchored_entry_time_sec": {
    "ANON-01": 1000.0,
    "ANON-02": 2000.0,
    "ANON-03": 3000.0,
    "ANON-04": 4000.0,
    "ANON-05": 5000.0
  },
  "strongest_unanchored_track": "ANON-01"
}
```
