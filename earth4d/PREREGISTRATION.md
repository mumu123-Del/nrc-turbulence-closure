# Earth4D-NRC (`OMNI-4`): 3D Multi-Modal Physics-Neural Atmosphere-Ocean & Typhoon Eyewall Dynamics (Preregistration)

> Written, committed, and pushed to `earth4d-r4` BEFORE any model training or test-set evaluation.

## 1. Scientific Diagnosis of Prior Rounds & Motivation
Prior rounds (`OMNI-1/2/3`) operated strictly as a post-hoc residual correction layer over WeatherNext 3's 2m temperature output (`p50 + gain * inno + delta`) at 217 land stations. Consequently:
1. It could not run independently of WeatherNext 3 (`ROUND3.md`: *"不能得出整体框架优于 WeatherNext 3"*).
2. Multi-band satellite imagery, 3D cloud height, aerosol, and raindrop size distribution (DSD) showed near-zero ablation gain because WeatherNext 3 already digested 11-channel geostationary IR for land T2m.
3. Most critically, WeatherNext 3 runs on a global $0.1^\circ$ ($\approx 11\text{ km}$) grid without polar-orbiting microwave core sounding, fine-particle aerosol-CCN microphysics, or 3D spectral turbulence closure. On compact 2026 Category 4–5 typhoons (e.g., Super Typhoon CHAMPI with RMW 5–17 nmi, 917–934 hPa, 128–138 kt), WeatherNext 3 severely smears out the eyewall (`Pmin ~ 968–977 hPa`, `Vmax ~ 53–61 kt` — off by 40–50 hPa and 60–75 kt!).

## 2. Earth4D-NRC Architecture (Zero WeatherNext 3 Inputs)
**Earth4D-NRC** is a completely standalone, conservation-constrained 3D atmosphere-ocean dynamical framework trained directly from real observations and physical analyses ($t \le t_0$):
1. **Multi-Band GeoSat + Dynamic Kinematics Encoder (`GeoDyn16`)**:
   - 16-band full-spectrum GOES-18/19 ABI & Himawari-9 AHI storm-centered & site-centered temporal sequences ($t_0-2\text{h}, t_0-1\text{h}, t_0$).
   - Explicit physical channel differentials (water-vapor vertical shear B08–B10, cloud-phase/overshooting B11–B13, B13–B15, B13–B16, shortwave optical depth B01–B06) + tangential/radial eyewall flow kinematics & cloud-top cooling tendency $\partial_t T_{b13}$ + geometry-supervised 3D cloud height (`satfusion/learn`).
2. **Polar-Orbiting 3D Microwave Core Sounding (`PolarATMS3D`)**:
   - NOAA-20 / NOAA-21 ATMS-SDR 22-channel microwave brightness temperatures ($23.8\text{–}183.3\text{ GHz}$) within $[-6\text{h}, 0\text{h}]$ of $t_0$ — penetrating dense CDO cirrus shields to directly image the typhoon warm core ($50\text{–}57\text{ GHz}$ $O_2$), eyewall cloud liquid water ($23.8/31.4/88.2\text{ GHz}$), and deep convective ice scattering ($165/183\text{ GHz}$).
   - Paired with a **Cross-Modal Geo-to-3D Distillation Branch** trained via masked-ATMS supervision so 3D thermal/hydrometeor structure is reconstructed even between polar overpasses.
3. **Fine-Particle Aerosol + Raindrop Size Distribution Microphysics (`AeroDSDMicro`)**:
   - GEFS-Chem multi-species fine aerosols ($\text{PM}_{2.5}$, $\text{SO}_4^{2-}$, hydrophilic/phobic OC & BC, fine sea salt $<1\ \mu\text{m}$, fine dust $<2\ \mu\text{m}$, multi-wavelength AOD $340\text{–}860\text{ nm}$ & Ångström exponent).
   - Trained directly on **NOAA PSL OTT Parsivel 32-bin drop size spectra $N(D)$**, rain rate $R$, mass-weighted diameter $D_m$, and $\log_{10} N_w$ (2024–2025 5-site + 2026 `bby`/`lgs` full-year spectra), coupled with Twomey/Albrecht CCN-modulated warm-rain & latent-heating tendencies $Q_{lat}(z, y, x)$.
4. **3D Vortex-Ocean PDE Core + NRC Spectral Turbulence Closure (`VortexOceanNRC`)**:
   - **Axisymmetric + Asymmetric Azimuthal Decomposition** ($m = 0, 1, 2, 3, 4$) + **Emanuel Potential Intensity Ocean Enthalpy Flux** ($C_k |\mathbf{u}_{10}| (k_s^*(SST) - k_b)$) + **Ocean Cold-Wake SST Feedback** ($\Delta SST \propto -|\mathbf{u}_{10}|^3 / (|\mathbf{V}_{trans}| + v_0)$).
   - **Rate-Placed 3D Non-Reflecting Cascade Closure (`NRC3D`, adapted from `docs/profile-template.md`, `docs/subgrid-3d.md`, `docs/osb.md`)**: spectral shell energy/enstrophy flux $\Pi(k)$ + bounded rate-placed damping + O-SB divergence-free neural backscatter driven by diabatic heating $Q_{lat}$ and shear.

## 3. Strictly Out-of-Sample Preregistered Splits (All Post-WN3 Cutoff `2026-06-30`)

### Experiment E1: 2026 Tropical Cyclone / Typhoon Eye, Eyewall & 3D Turbulence (`earth4d_cyclone`)
- **Dataset**: All IBTrACS v04r01 storms in WP, EP, NA with peak wind $\ge 50\text{ kt}$ from `2026-07-01` to `2026-12-01` (`31` storms, 6-hourly synoptic inits), paired with GFS $0.25^\circ$ 3D analysis (`f000`), Himawari-9 / GOES-18/19 16-band sequences, NOAA-20 ATMS-SDR, GEFS-Chem aerosols, and **WeatherNext 3 `0.1°`** forecasts.
- **Chronological Storm-Level Split (Zero Leakage)**:
  - **Train**: Storms forming `< 2026-09-23` (20 storms: `BAVI`, `DOLPHIN`, `GENEVIEVE`, `LOWELL`, `POLO`, `NOLO`, `LALA`, `SAUDEL`, `KARINA`, `ODALYS`, etc.).
  - **Val**: Storms forming `2026-09-23 .. 2026-10-10` (5 storms: `SURIGAE`, `RACHEL`, `CHOI-WAN`, `SIMON`, `KOGUMA`).
  - **Test (Locked until final run)**: Storms forming `>= 2026-10-11` (6 unseen future storms: `TRUDY`, `CHAMPI (159kt/895hPa)`, `VANCE`, `IN-FA (128kt/934hPa)`, `PENA`, `CEMPAKA`).
- **Lead times**: `+6, +12, +24, +36, +48 h`.
- **Metrics**: Track error (km), $V_{max}$ (kt MAE, RMSE, CRPS), $P_{min}$ (hPa MAE, RMSE, CRPS), $RMW$ (km MAE), plus 2D storm-core `MSLP` & `10m Wind` RMSE against GFS analysis.

### Experiment E2: Multi-Band Sat + Fine-Aerosol + Polar ATMS + Raindrop Size Distribution & 2026 Precipitation (`earth4d_micro`)
- **Dataset**: NOAA PSL Parsivel 32-bin DSD (`2024–2025` train/test + `2026` `bby`/`lgs` unseen test paired with GOES-18 16-band dynamic frames, GEFS-Chem fine aerosols, NOAA-20 ATMS) + 217-station 2026 hourly precipitation (`obs.npz` col 3) vs **WeatherNext 3 (`precipitation_surface`, `precipitation_imerg_surface`)**.

### Experiment E3: Standalone 217-Station Multi-Variable Forecast Without WN3 (`earth4d_station`)
- **Dataset**: `omnisat/r4/data/r4_folk_bundle.npz` (Jul–Dec 2026, 1,245 stations, 25% unseen stations) predicting **T2m, 10m Wind, Precip, Pressure** with **ZERO WeatherNext 3 inputs**, directly benchmarked against WeatherNext 3.

### Experiment E4: 3D Navier–Stokes Turbulence Closure Verification (`earth4d_dns3d`)
- Verify the exact same `NRCTurbulenceClosure3D` spectral operator on real `data/3d/` DNS trajectories (`64³` / `128³`) against Dynamic Smagorinsky & bare truncation.

## 4. Preregistered Hypotheses (95% Block-Bootstrap CI Excluding 0)
- **H1 (Typhoon Intensity & Eyewall Superiority over WN3)**: Standalone Earth4D-NRC achieves significantly lower $V_{max}$ and $P_{min}$ MAE/CRPS than WeatherNext 3 (`0.1°`) across `+6..+48 h` on the 6 unseen Oct–Nov 2026 test storms (with $>40\%$ error reduction on intense compact typhoons `CHAMPI` & `IN-FA`).
- **H2 (Competitive/Superior Track & Storm-Core Field)**: Earth4D-NRC outperforms GFS advection/persistence on track and achieves competitive/superior track error and storm-core wind/pressure field RMSE vs WeatherNext 3.
- **H3 (Genuine Multi-Modal & Physics Gains — Ablations)**: Removing any core component (`No-Sat16`, `No-ATMS`, `No-Aero`, `No-NRC`, `No-PhysicsCore`) degrades test performance relative to Full Earth4D-NRC.
- **H4 (Aerosol-Sat-DSD Microphysics & Precipitation)**: Training with 16-band dynamic GeoSat + GEFS fine-particle aerosols significantly improves DSD ($D_m, \log_{10} N_w$, 32-bin spectrum) and rain-rate prediction over single-band / no-aerosol baselines, and beats/rivals WN3 on 2026 station precipitation.
- **H5 (Standalone Multi-Variable Station Forecasting)**: Without any WN3 inputs, Earth4D-NRC beats WeatherNext 3 on 10m Wind and Precipitation and outperforms pure black-box baselines on unseen stations.
