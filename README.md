# FaradayWavesAnalyzer

**WaveLab** is an interactive desktop tool for analysing photographs of Faraday waves on a water surface. It finds the rim of the container, corrects its elliptical appearance, detects the wave pattern's intensity extrema and estimates the dominant azimuthal mode.

## What even are Faraday waves?

Faraday waves are standing waves that form on the free surface of a liquid when its container is shaken vertically. Michael Faraday described them in 1831.

<p align="center">
  <img src="faraday_sketch.svg" alt="Side view of a vibrated dish with a standing wave on the water surface" width="600">
  <br>
  <em>Schematic side view (not to scale)</em>
</p>

Below a critical shaking acceleration the surface stays essentially flat, apart from a small meniscus effect near the walls. Above it, the flat surface becomes unstable and a regular pattern grows. This is a *parametric instability*: the shaking periodically changes the effective gravity, much as a child pumping a swing changes a parameter of the swing. The waves usually oscillate at **half the driving frequency**.

The wavelength is set mainly by the driving frequency. For an ideal liquid of depth $h$, density $\rho$ and surface tension $\sigma$, the wavenumber $k = 2\pi/\lambda$ follows from the dispersion relation

$$\omega^2 = \left(gk + \frac{\sigma}{\rho}k^3\right)\tanh(kh), \qquad \omega = \pi f$$

where $f$ is the driving frequency. A higher frequency gives a shorter wavelength.

Depending on the frequency, amplitude, liquid and container, the pattern can form stripes, squares, hexagons or more complex structures. In a small circular container the walls strongly shape it, and near onset it often resembles a single circular mode

$$\eta(r,\theta,t) \propto J_m(kr)\cos(m\theta)\cos(\omega t)$$

where $\eta$ is the surface height, $J_m$ is a Bessel function and $m$ counts the nodal diameters. This is the angular symmetry that WaveLab tries to identify. Because a photograph records reflected or transmitted light rather than height, the intensity pattern can show a different symmetry (often $2m$), so check the reported value against the image.

## Features

- Automatic inner-rim detection (Hough circle seed and ellipse fit), or manual point selection
- Ellipse-to-circle correction of tilted views
- Band-pass filtering with adjustable scales
- Detection of dark, bright or both types of extrema
- Polar unwrapping and angular Fourier spectrum
- Export of the figure (PNG) and peak data (CSV)

## Download

### Windows

[Download WaveLab](https://github.com/Kariyou/FaradayWavesAnalyzer/releases/latest)

Unzip and run `WaveLab.exe`. If you get Windows warning, click "More info" and then "Run anyway".

## Source installation

Requires Python 3 with Tkinter (included in the standard Windows installer).

```bash
git clone https://github.com/Kariyou/FaradayWavesAnalyzer.git
cd FaradayWavesAnalyzer
pip install numpy opencv-python scipy matplotlib
```

## Running

```bash
python "wave_lab_v2 (1).py"
```

Sample photographs are in the `slikeFaraday/` folder.

## Usage

1. **Open photograph** (JPG, PNG, TIFF or BMP).
2. **Mark the inner rim** in one of two ways:
   - *Automatic:* press **Select centre**, click near the middle of the water surface, then press **Auto detect rim (Hough)**.
   - *Manual:* click 8–12 points around the whole inner rim (at least 5 are required).
3. Check that the green ellipse follows the rim. If it does not, press **Reset** and mark it manually.
4. Adjust the detection settings and choose **Dark**, **Bright** or **Both**.
5. Press **Run analysis**.
6. Press **Export PNG + CSV** to save the results.

## Detection settings

Lengths are given as fractions of the corrected rim radius R.

| Setting | Default | Range | Meaning |
|---|---|---|---|
| Analysis radius | 0.65 | 0.2 – 0.9 | Radius of the analysed central disk |
| Noise smoothing | 0.015 | 0.004 – 0.05 | Gaussian width that suppresses fine noise |
| Background scale | 0.15 | 0.06 – 0.30 | Gaussian width used to remove uneven lighting |
| Minimum spacing | 0.10 | 0.025 – 0.25 | Smallest allowed distance between peaks |
| Detection threshold | 0.9 | 0.2 – 3 | Required peak height in standard deviations |

## Output

### Summary values

- **N**: number of detected optical extrema
- **m**: angular mode with the most power in the intensity pattern
- **b/a**: ratio of the minor to the major axis of the fitted rim

### Panels

1. Original photograph with rim and peaks
2. Corrected surface and analysis radius
3. Detected peaks
4. Filtered intensity
5. Polar map (angle against r/R)
6. Angular power spectrum

### CSV columns

| Column | Description |
|---|---|
| `peak` | Peak number, strongest first |
| `original_x_px`, `original_y_px` | Position in the original photograph |
| `corrected_x_px`, `corrected_y_px` | Position in the corrected image |
| `r_over_R` | Radial position relative to the rim radius |
| `angle_deg` | Angle in the corrected image, counterclockwise from the +x axis |
| `N`, `m` | Summary values, repeated on each row |

## How it works

1. An ellipse is fitted to the rim points and mapped by an affine transform to a circle with R = 450 px.
2. The difference of two Gaussian blurs isolates structures of the wave pattern's size.
3. Local maxima above the threshold are kept, subject to the minimum spacing.
4. The filtered image is unwrapped into polar coordinates, and a Fourier transform over angle is averaged across radii to give the spectrum.

## Limitations

- The analysis is based on image brightness, which depends on lighting and reflections. It does not measure surface height.
- The correction is affine, so it does not remove full perspective distortion or lens distortion.
- The corrected image is rotated to align with the ellipse axes, so `angle_deg` is not an angle in the original photograph. Do not compare absolute angles between photographs without accounting for this.
- The angle in the polar map increases clockwise on the image, opposite to `angle_deg` in the CSV.
- **N** and **m** depend on the chosen settings. Use the same settings when comparing photographs.

## Troubleshooting

- **"No circle found"**: click closer to the centre, or mark the rim manually.
- **"Cannot read this photograph"**: check the file format. On Windows, OpenCV can also fail on paths containing non-ASCII characters (such as č, š, ž).
