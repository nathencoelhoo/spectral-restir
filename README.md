# spectral-restir

A **spectral Vulkan renderer for dispersive caustics** (white light split by a glass prism), with a statistical
test harness that checks every estimator against brute-force references. It started as an attempt to run ReSTIR
over wavelength; the measurements steered it somewhere else (see "What worked, what didn't").

The repository name is historical. The renderer is headless: it writes images, it is not a real-time app.

## Results at a glance

All numbers come from CI on Mesa's CPU Vulkan driver (lavapipe), 160x120 or 256x192 images, compared with
high-sample references. Ratios below 1 mean the new method has lower error. Details and caveats: `docs/DESIGN.md`.

| Technique | What it does | Measured effect | Bias check |
|---|---|---|---|
| **Light tracing** for the caustic channel (modes 5, 6) | photons from the light, aimed at the prism, splatted to the camera | MSE ratio vs 8 camera-side candidates: 0.022, 0.081, 0.222 at 16, 64, 256 frames (understated: the reference's own noise sets a floor); photons cost 2x to 4x a candidate | none detected at roughly 1% to 3% resolution; full image matches the reference to 0.15% |
| **Wavelength splitting** (reuse bit 4) | after the first glass vertex each of the four stratified wavelengths continues as its own path | MSE ratio 0.21 to 0.32 (prism) and 0.25 to 0.35 (near floor) at equal frames, 2.1x to 2.5x the time, so about 1.3x to 2.2x better at equal time there | none detected, to 0.03% on region means |
| **ReSTIR** on the caustic channel (modes 3, 4) | resamples wavelength-carrying random-replay paths, temporal and spatial reuse with pairwise MIS | spatial-only reuse: MSE ratio 0.72 to 0.95 (a modest gain); temporal reuse 1.6 to 2.7 and temporal+spatial 1.0 to 1.7 (worse than plain candidates) | none detected at roughly 2% to 5% resolution |

## What worked, what didn't

- **Random replay with the wavelength inside the random numbers is exact and unbiased**, so dispersion needs no
  special shift mapping on a flat-faced prism: in the CPU model a successful path stays successful 63% to 97% of
  the time at nearby pixels with an identical value. It is the resampling that doesn't pay: the target function is
  the full (expensive) contribution, so ReSTIR can only pool candidates, and only about 7% of camera-side
  candidates reach the light at all.
- **Light tracing attacks that directly**: photons are aimed at the prism, almost all land in the caustic, and
  each carries its own wavelength. It replaces the ReSTIR caustic channel without MIS because the base estimator
  already skips exactly the events it counts.
- **Wavelength splitting** removes most of the single-wavelength "rainbow speckle" on pixels that see through glass.
- Early optimism did not survive measurement: a 1D toy predicted 2.5x to 4x from ReSTIR reuse; the GPU
  showed none for the full configuration. The write-up keeps the superseded claims, marked as such.

## Quick start

Needs a C++20 compiler, CMake, the Vulkan headers, `glslc`, and a Vulkan 1.3 device with ray query support
(an RTX/RX 6000+/Arc GPU, or Mesa lavapipe 24.1+ on the CPU). On Ubuntu:

```
sudo apt-get install -y cmake build-essential libvulkan-dev vulkan-tools mesa-vulkan-drivers glslc
cmake -B build && cmake --build build
ctest --test-dir build --output-on-failure       # CPU tests (no GPU needed)
./build/sr_probe                                  # lists ray-query-capable GPUs
./build/sr_render 0 64 64 64 build/pathtrace.spv furnace.ppm            # furnace test: prints PASS, mean Y = 1
./build/sr_render 1 800 600 1024 build/pathtrace.spv prism.ppm          # prism under an area light
./build/sr_render 5 800 600 256 build/pathtrace.spv best.ppm - 0 0 4 4  # light tracing + wavelength splitting
```

Only tested on lavapipe (CPU Vulkan) so far, not on hardware GPUs.

## Render modes

`sr_render <mode> <width> <height> <frames> <pathtrace.spv> <out.ppm> [raw.pfm|-] [frameOffset] [candidates] [reuse] [photons] [scene]`

| mode | what it renders |
|---|---|
| 0 | furnace: glass prism in a uniform white environment (must render as 1.0) |
| 1 | prism scene: spectral path tracing with next-event estimation and MIS |
| 2 | same scene, brute force (no NEE): an unbiased reference for mode 1 |
| 3 | mode 1 with the caustic channel split out and estimated by ReSTIR (`candidates`, `reuse` bits 1 = temporal, 2 = spatial) |
| 4 | the ReSTIR caustic channel only (measurement) |
| 5 | mode 1 with the caustic channel estimated by light tracing (`photons` per pixel per frame) |
| 6 | the light-traced caustic channel only (measurement) |

`scene` 0 is the BK7 prism (default); `scene` 1 is a diamond brilliant (30 facets, Sellmeier diamond, deeper path
limits because diamond traps light). `reuse` bit 4 (value 4) switches on wavelength splitting in modes 0, 1, 3 and 5. `.pfm` is linear sRGB for
measurement; `.ppm` is tone-mapped for viewing. Render references with a different `frameOffset` than the test.

## How it is verified

CI (`.github/workflows/ci.yml`) builds everything, then compares each estimator with high-sample references:
a furnace test, a per-region bias z-test (`scripts/region_bias.py`; `REGION_TILE=16` for correlated noise),
convergence (RMSE should fall like 1/sqrt(N)), negative controls (a deliberately broken render must be detected),
and efficiency tables at equal cost (`scripts/*_efficiency.py`). Results appear on each run's Summary page.
CPU models in `tests/` check the math first (Fresnel, MIS, spectral weights, reuse unbiasedness).

## Repository layout

```
src/main.cpp               ray-query capability probe
src/render.cpp             headless renderer: BLAS/TLAS, compute passes, PPM + linear PFM output
shaders/pathtrace.comp     the renderer (path tracer, NEE+MIS, ReSTIR, light tracing, wavelength splitting)
shaders/spectral.glsl      hero-wavelength sampling, CIE fit, Sellmeier dispersion, light spectrum
shaders/reservoir.glsl     early reservoir sketch (unused; the live reservoir is in pathtrace.comp)
tests/                     CPU models and unit tests (run by ctest and by CI)
tools/compare.cpp          RMSE / relMSE / bias between two PFM images
scripts/                   region_bias.py, convergence.py, restir_efficiency.py, lt_efficiency.py, split_efficiency.py,
                           scene_efficiency.py (all estimator configurations in one scene, REGION_SCENE=1 for the gem)
experiments/               CPU toys behind the design decisions (not in CI)
docs/DESIGN.md             lab notebook: every experiment, with numbers and caveats
```

## Limitations

- Two scenes, each one glass object (BK7 prism or diamond brilliant) on a diffuse floor with one area light and a
  pinhole camera. Scene constants (bounding spheres, light, floor normal) are hard-coded in the shader. The diamond
  scene is verified on the CPU (docs/DESIGN.md); its GPU verification is in progress.
- Light tracing handles floor seen directly; floor seen through the prism and chains that start at a later
  bounce stay with the base estimator.
- Bias is excluded only to about 1% to 3% per region (caustic channel) and 0.03% (full-image region means).
- Timings come from a shared software-Vulkan runner and are indicative only. Not tested on real GPUs.

## Lessons from the harness

- A CPU test caught a wrong hero-wavelength weight (1/sum of pdfs is only valid for wavelength-space
  stratification): the mean was 134.7 instead of 106.9.
- The original random seeding gave 56% to 72% duplicate seeds across (pixel, frame) pairs, correlating noise.
- A per-pixel z-test gave a false failure (z = -5.95, no bias) on spatially correlated noise; tile-based
  standard errors fixed it, at the cost of power.
- A cost miscount (29 vs 24 evaluations) and an over-friendly toy (a lens instead of a prism) both made
  ReSTIR look better than it was.

## Related work

- Hero wavelength spectral sampling: Wilkie et al., 2014.
- ReSTIR PT and generalized RIS (random replay, pairwise MIS): Lin et al., 2022.
- A Waseda thesis proposing resampling for spectral path tracing, and a GraphiCon 2025 paper on spatiotemporal
  resampling for wave optics (neither real-time); the "Spectra" Blender addon (Rust + Vulkan, ReSTIR BDPT).

## License

MIT (see `LICENSE`).
