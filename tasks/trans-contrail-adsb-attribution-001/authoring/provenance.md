# Provenance: `trans-contrail-adsb-attribution-001`

## Source Dataset
- **Dataset**: EUROCONTROL Ground-based Visible Contrail Camera System (GVCCS)
- **Source Identifier**: `zenodo:16612390` (published 2025-07-30)
- **License**: `CC-BY-4.0`
- **Human Subject Policy**: `strict_zero_face` (upward-looking whole-sky hemispheric atmospheric imagery and anonymized radar spherical viewing angles only; zero people or faces).

## Asset Construction & De-Identification
1. **Video (`environment/assets/sky_timelapse.mp4`)**:
   - Full 2-hour 240-frame clear winter daylight test sequence (`video_id = 6`, 30 s native cadence).
   - Encoded as standard silent `1024 x 1024` H.264 `yuv420p` MP4 at `10 fps` (`24.0 s`, `CRF 17`, `-an -map_metadata -1`, `~13.47 MiB`), stripping all container/EXIF metadata and audio streams.
2. **Unsynchronized Anchored Radar Trajectories (`environment/assets/adsb_tracks.csv`)**:
   - 35 commercial flights (`FL-01`..`FL-35`) spanning the 2-hour window: 7 contrail-forming flights, 12 verified dry high-altitude flights (`>= 30,000 ft`), and 16 low/mid-altitude flights (`< 30,000 ft`).
   - Removed all pixel coordinates (`PIXEL_X`, `PIXEL_Y`), source IDs, absolute UTC timestamps, `frame_float`, and geographic coordinates; applied an unknown camera mounting azimuth offset (`137.4 deg`) and unknown constant radar-to-video clock offset (`clock_offset_sec = -142.0 s`, with boundary endpoints trimmed asymmetrically so CSV min/max timestamps cannot leak the offset).
3. **Timestamp-Stripped Unanchored Contrail Trajectories (`environment/assets/unanchored_tracks.csv`)**:
   - 5 globally unique contrail-forming flights (`ANON-01`..`ANON-05`, deterministically shuffled) stripped of absolute timestamps (`rel_time_sec` starts at `0.0`), requiring full-video spatiotemporal localization across `[0, 7170] s`.

## Ground Truth & Anti-Shortcut Verification
- True rectified tangent-plane projection (`rectilinear`, `f = 136.4 px`, `phi0 = 137.4 deg`) matches EUROCONTROL pixel coordinates with `0.0006 px` median residual across 56,695 points.
- Blind 4D self-calibration recovers `(rectilinear, f, phi0, dt)` without projection formula or clock-offset hints, while naive unnormalized or unmasked 4D searches fall into false 180-degree glare/compression peaks.
- Anchored flights show a `4.71x` ridge separation cliff between all 7 contrail-forming and all 28 non-forming flights; all 5 unanchored tracks match globally within `<= 8.0 s` (`2.17x–10.55x` peak-to-runner-up cliffs).
