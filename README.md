# One-Pitch-Averaged Transverse Velocity Field

MATLAB post-processing code for calculating the one-pitch-averaged transverse velocity field of massless fluid tracers in a repeated-step microchannel.

For each valid tracer crossing,

\[
v_y = \frac{y(x+\mathrm{pitch})-y(x)}{\Delta t},
\qquad
v_z = \frac{z(x+\mathrm{pitch})-z(x)}{\Delta t}.
\]

The velocity of each tracer is calculated before spatial binning, converted to mm/s, and median-averaged within each cross-sectional bin.

## Main analysis settings

- Inlet tracers: 1,000 massless fluid tracers
- Repeated structure: 30 steps
- Step pitch: 1,040 µm
- Channel cross-section: 80 × 43 µm
- Spatial bin size: 2 × 2 µm²
- Aggregation: component-wise median
- Velocity unit: mm/s
- Default scale vector: 30 mm/s
- Raster export resolution: 600 DPI

## Input data

The COMSOL particle-evaluation CSV must contain numeric columns in the following order:

```text
Time | qx(Particle 1 ... N) | qy(Particle 1 ... N) | qz(Particle 1 ... N)
```

The default input filename is:

```text
Particle Evaluation X0.csv
```

The CSV and COMSOL model are not included in this repository.

**The COMSOL model is available from the author upon request.**

Contact: **Hyo Geun Yun**  
Email: **yhg0971@gmail.com**

## Usage

1. Place `Particle Evaluation X0.csv` in the same directory as the MATLAB script.
2. Open `one_pitch_transverse_velocity.m`.
3. Adjust parameters under `USER SETTINGS` when necessary.
4. Run the script.

The script creates a dedicated output folder containing:

```text
one_pitch_velocity_field_output/
├── one_pitch_velocity_field.png
├── one_pitch_velocity_field.tif
├── one_pitch_velocity_field.svg
├── velocity_scale_overlay_30mm_s.png
├── velocity_scale_overlay_30mm_s.svg
├── one_pitch_binned_velocity.csv
├── one_pitch_raw_velocity.csv
└── one_pitch_velocity_summary.txt
```

The main vector field and scale vector are exported separately. To preserve the exact scale relationship, place both files at the same size when combining them.

## Calculation workflow

1. Interpolate each tracer position and crossing time at two equivalent planes separated by one pitch.
2. Reject trajectories that do not cross both planes or contain large numerical jumps.
3. Calculate `DeltaY`, `DeltaZ`, and the individual transit time `DeltaT`.
4. Calculate `Vy = DeltaY/DeltaT` and `Vz = DeltaZ/DeltaT`.
5. Convert velocities from µm/s to mm/s.
6. Group vectors by the initial transverse position.
7. Calculate the median `Vy` and `Vz` within each 2 × 2 µm² bin.
8. Export publication-quality raster and vector figures.

## Interpretation

The resulting field represents one-pitch-averaged secondary-flow velocity of ideal massless fluid tracers. It does not directly represent finite-size inertial particle focusing because massless tracers do not experience inertial lift forces.

## Author

Hyo Geun Yun  
Department of Biomedical Engineering, Hanyang University  
Email: yhg0971@gmail.com

## Reference

This analysis was developed with reference to the following study on geometry-induced secondary flow and inertial focusing:

A. J. Chung, D. R. Gossett, and D. Di Carlo,  
“Three Dimensional, Sheathless, and High-Throughput Microparticle Inertial Focusing Through Geometry-Induced Secondary Flows,”  
*Small*, vol. 9, no. 5, pp. 685–690, 2013.  
[https://doi.org/10.1002/smll.201202413](https://doi.org/10.1002/smll.201202413)

