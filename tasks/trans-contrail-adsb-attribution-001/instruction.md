# Sparse-Anchor 6-DOF Sky-Camera Self-Calibration, Mass 3D-Perspective Mode-A Airspace Reconstruction, Contrail Attribution & Jet-Stream Wind Metrology

## Context

Commercial aircraft transiting cold, ice-supersaturated upper-tropospheric air generate visible linear condensation trails (contrails) that subsequently advect horizontally with the ambient upper-level wind field, whereas aircraft cruising through drier air masses leave no trail. You are given a 2-hour cropped whole-sky time-lapse recording from an **uncalibrated** fixed zenith-pointing ground camera (with an **unknown off-center optical zenith principal point**) together with two anonymized radar trajectory files containing **no pixel coordinates**:

1. **Sparse anchored ADS-B radar tracks** (`adsb_tracks.csv`): **23** flights (`FL-01` through `FL-23`) recorded on an unsynchronized radar receiver clock with an unknown constant offset relative to the video timeline, reporting full 3D viewing geometry (`radar_azimuth_deg`, `zenith_deg`, `altitude_ft`).
2. **Mass unanchored Mode-A primary-radar tracks** (`unanchored_tracks.csv`): **34** anonymous high-altitude flights (`ANON-01` through `ANON-34`) that are **distinct from all 23 flights in `adsb_tracks.csv`**, whose absolute timestamps **and barometric altitudes (`Mode-C`) were both lost** during logging — only elapsed seconds since radar sector entry (`rel_time_sec`, starting at `0.0`), radar azimuth (`radar_azimuth_deg`), and **2D horizontal ground range** (`horiz_range_m`, with **no `zenith_deg` and no `altitude_ft`**) are available. Multiple flights traverse congested parallel airways minutes apart, and **some** of these 34 unanchored tracks formed visible contrails during the 2-hour recording while **others were dry non-forming decoys** that produced no contrail in the video.

## Input Files

1. `/workspace/assets/sky_timelapse.mp4`
   - Silent `900 x 900` RGB H.264 time-lapse video containing **240 frames** (`frame_idx = 0..239`), encoded at **10 fps** (`24.0 s`).
   - Each consecutive frame represents a real atmospheric observation interval of **30.0 seconds** (`t_video_sec = 30.0 * frame_idx`, spanning `0.0 s` to `7170.0 s`).
   - The video is an **off-center crop** of a zenith-pointing sky camera; the true zenith optical principal point `(c_x, c_y)` is **not** at the image center `(450, 450)` and must be jointly calibrated from the imagery (guaranteed within `±100 px` of image center).
   - Sky directions `(radar_azimuth_deg, zenith_deg)` project into `900 x 900` image coordinates via:
     $$x = c_x + r(\theta_{\text{zenith}}) \sin(\phi_{\text{radar}} + \phi_0), \qquad y = c_y - r(\theta_{\text{zenith}}) \cos(\phi_{\text{radar}} + \phi_0)$$
     where $\theta_{\text{zenith}}$ is zenith angle in radians, $\phi_{\text{radar}}$ is radar azimuth in radians, $\phi_0 \in [0^\circ, 360^\circ)$ is the unknown camera mounting azimuth offset (`camera_azimuth_offset_deg`), `(c_x, c_y)` is the unknown optical zenith principal point (`camera_principal_point_xy`), and the radial lens projection $r(\theta)$ belongs to one of the four standard zenith-pointing lens conventions (`"rectilinear"`, `"equidistant"`, `"equisolid"`, or `"stereographic"`) with unknown effective focal length $f > 0$ in pixels.

2. `/workspace/assets/adsb_tracks.csv`
   - Unsynchronized ADS-B radar observations for **23** anonymized commercial flights (`FL-01` through `FL-23`).
   - Columns: `flight_id`, `radar_time_sec`, `radar_azimuth_deg` (`[0, 360)`), `zenith_deg`, `altitude_ft`, `ground_speed_kt`.
   - The radar receiver clock has an unknown constant offset `clock_offset_sec` relative to the video clock:
     $$t_{\text{video\_sec}} = \text{radar\_time\_sec} + \text{clock\_offset\_sec}$$

3. `/workspace/assets/unanchored_tracks.csv`
   - Timestamp-stripped, **altitude-stripped (Mode-A)** primary-radar ground tracks for **34** distinct high-altitude flights (`ANON-01` through `ANON-34`, none of which appear in `adsb_tracks.csv`).
   - Columns: `track_id`, `rel_time_sec` (starting at `0.0`), `radar_azimuth_deg`, `horiz_range_m`, `ground_speed_kt`.
   - Horizontal ground range `horiz_range_m` relates to aircraft cruise altitude $H_{\text{m}} = 0.3048 \times \text{altitude\_ft}$ via $\tan(\theta_{\text{zenith}}) = \text{horiz\_range\_m} / H_{\text{m}}$. Thus, for each contrail-forming Mode-A track, **both** its absolute video entry timestamp $\text{entry\_time\_sec} \in [0.0, 7170.0]$ **and** its true cruise altitude `altitude_ft` (typically `28,000–43,000 ft`) are uniquely observable from the contrail's 3D perspective geometry, sky displacement, angular ground speed, and wind-advected wake in the video, subject to global 1-to-1 contrail exclusivity across all anchored and unanchored flights.
   - If a track is a **dry non-forming decoy** (no matching unattributed freshly formed contrail exists anywhere in the video), both its entry timestamp and inferred altitude must be reported as `null`.

## Task Requirements

Jointly analyze `/workspace/assets/sky_timelapse.mp4`, `/workspace/assets/adsb_tracks.csv`, and `/workspace/assets/unanchored_tracks.csv` to solve the full **6-DOF** camera-and-clock self-calibration from the sparse anchor set, classify all 23 anchored flights, measure the upper-level jet-stream wind velocity, and jointly reconstruct entry time and 3D cruise altitude across all **34** Mode-A unanchored tracks via globally exclusive contrail attribution while rejecting all dry decoys (and without double-assigning any anchored or unanchored contrail).

Compute and report:

1. `camera_projection_model`: the true radial projection family (`"rectilinear"`, `"equidistant"`, `"equisolid"`, or `"stereographic"`).
2. `camera_focal_length_px`: calibrated effective focal length $f$ in pixels under the identified projection model.
3. `camera_azimuth_offset_deg`: calibrated camera mounting azimuth offset $\phi_0 \in [0, 360)$ in degrees.
4. `camera_principal_point_xy`: `[c_x, c_y]` calibrated zenith optical principal point in `900 x 900` video pixel coordinates.
5. `clock_offset_sec`: calibrated radar-to-video clock offset in seconds (`t_video_sec = radar_time_sec + clock_offset_sec`).
6. `anchored_contrail_forming_flights`: sorted list of all `flight_id` values in `adsb_tracks.csv` that visibly generate a freshly formed linear contrail along their wake during transit.
7. `anchored_non_forming_high_altitude_flights`: sorted list of all `flight_id` values in `adsb_tracks.csv` whose median `altitude_ft` (across their rows in `adsb_tracks.csv`) is `>= 30000` ft, yet visibly produce **no** contrail.
8. `anchored_contrail_peak_frames`: JSON object mapping each `flight_id` in `anchored_contrail_forming_flights` to the integer video frame index (`0..239`) where that flight's own freshly formed contrail wake immediately behind the aircraft reaches peak visibility during transit.
9. `anchored_contrail_forming_mean_altitude_ft`: arithmetic mean of per-flight median `altitude_ft` (in feet, rounded to 1 decimal place) across all flights in `anchored_contrail_forming_flights`.
10. `unanchored_entry_time_sec`: JSON object mapping every `track_id` (`"ANON-01"` through `"ANON-34"`) to either its recovered absolute video entry timestamp (`entry_time_sec` in seconds, corresponding to `rel_time_sec = 0.0`) if that track visibly formed a contrail during the recording, OR `null` if it is a dry decoy.
11. `unanchored_inferred_altitude_ft`: JSON object mapping every `track_id` (`"ANON-01"` through `"ANON-34"`) to either its 3D-perspective-inverted cruise altitude in feet (`altitude_ft`) if that track visibly formed a contrail during the recording, OR `null` if it is a dry decoy.
12. `jet_stream_wind_speed_mps`: ambient upper-level horizontal wind speed (in **meters per second**, `m/s`) at cruise altitude (`FL320–FL400`), measured from the multi-frame horizontal advection of persistent contrails across consecutive 30-second frames using the calibrated lens geometry and aircraft altitudes (`1 ft = 0.3048 m`).
13. `jet_stream_wind_from_radar_azimuth_deg`: ambient upper-level meteorological **"wind FROM" compass azimuth** in degrees in `[0, 360)` expressed in the **`radar_azimuth_deg` coordinate frame** (i.e., if persistent contrails drift *toward* radar azimuth $\alpha_{\text{toward}}$, the wind blows *from* $(\alpha_{\text{toward}} + 180^\circ) \bmod 360^\circ$).

## Output Format

Write valid JSON to `/workspace/answer.json` matching this exact schema (placeholder values only):

```json
{
  "camera_projection_model": "equidistant",
  "camera_focal_length_px": 180.0,
  "camera_azimuth_offset_deg": 45.0,
  "camera_principal_point_xy": [430.0, 470.0],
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
    "ANON-02": null,
    "ANON-03": 3000.0
  },
  "unanchored_inferred_altitude_ft": {
    "ANON-01": 36000.0,
    "ANON-02": null,
    "ANON-03": 38000.0
  },
  "jet_stream_wind_speed_mps": 45.0,
  "jet_stream_wind_from_radar_azimuth_deg": 270.0
}
```
