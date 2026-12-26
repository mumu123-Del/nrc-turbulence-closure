"""Global configuration for the NRC framework.

Three presets are provided:

``verify``
    Tiny CPU-sized grids used by the verification harness.  Runs in seconds.
``typhoon``
    The storm-centred research configuration (single storm, 3 km effective
    inner-mesh, 64 levels, full microphysics + turbulence closure).
``global``
    The pan-earth configuration that is compared against WeatherNext 3
    (0.09 deg outer mesh with storm-centred telescoping nests, 96 levels,
    coupled ocean mixed layer, 50-member diffusion ensemble).

The important structural point: **the same code path** is used for all three
presets.  Only sizes change, which is what makes the CPU verification
harness meaningful for the GPU configuration.
"""

from __future__ import annotations

from dataclasses import dataclass, field, asdict
from typing import Dict, List


@dataclass
class GridConfig:
    # storm-centred cylindrical mesh
    nr: int = 32                 # radial nodes
    ntheta: int = 32             # azimuthal nodes
    nz: int = 8                  # vertical levels
    r_max_km: float = 512.0      # half-domain radius
    r_min_km: float = 4.0        # inner radius (eye centre is a point)
    z_top_km: float = 24.0
    z_surface_km: float = 0.0
    # diagnostics
    azimuthal_truncation: int = 8   # eddy / mean decomposition wavenumber cut


@dataclass
class PhysicsConfig:
    # closure switches
    use_nrc_closure: bool = True
    use_microphysics: bool = True
    use_radiance_operator: bool = True
    use_ocean_coupling: bool = True
    # constants
    kappa: float = 0.41            # von Karman
    g: float = 9.81
    cp: float = 1005.7
    cv: float = 718.0
    rd: float = 287.05
    rv: float = 461.5
    p0: float = 1000.0             # hPa
    omega: float = 7.2921e-5
    rho_l: float = 1000.0
    # turbulence defaults (all learnable in the model)
    c_mu0: float = 0.0845
    c_mu1: float = 1.6             # Richardson damping of c_mu
    c_eps: float = 0.16
    c_b: float = 0.42              # Ozmidov length coefficient
    c_f: float = 0.2               # Rossby length coefficient
    c_eye: float = 0.15            # eyewall-aware mixing length coefficient
    sigma_eye: float = 18.0        # km, eyewall annulus width
    pr_t: float = 0.85             # turbulent Prandtl
    sc_t: float = 0.90             # turbulent Schmidt for moisture/aerosol


@dataclass
class ModelConfig:
    d_model: int = 24
    n_heads: int = 4
    n_layers: int = 2
    d_ff: int = 48
    n_cascade: int = 2              # multi-resolution / spectral cascade blocks
    d_spectral: int = 12            # per-band satellite embedding
    d_micro: int = 10               # DSD / aerosol embedding
    n_movie_frames: int = 4         # geostationary animation length
    dropout: float = 0.0
    use_fourier_features: bool = True
    n_fourier: int = 6


@dataclass
class TrainConfig:
    lr: float = 3e-2
    steps: int = 60
    batch_size: int = 1
    weight_decay: float = 0.0
    betas: tuple = (0.9, 0.98)
    loss_weights: Dict[str, float] = field(
        default_factory=lambda: {
            "state": 1.0,
            "spectral": 0.5,
            "gradient": 0.25,
            "turbulence": 0.6,
            "realizability": 0.35,
            "dsd": 0.8,
            "aerosol": 0.4,
            "radiance": 0.7,
            "conservation": 0.5,
            "intensity": 0.3,
            "vorticity": 0.2,
        }
    )


@dataclass
class NRCConfig:
    grid: GridConfig = field(default_factory=GridConfig)
    physics: PhysicsConfig = field(default_factory=PhysicsConfig)
    model: ModelConfig = field(default_factory=ModelConfig)
    train: TrainConfig = field(default_factory=TrainConfig)
    seed: int = 7
    name: str = "nrc-typhoon"

    def to_dict(self) -> dict:
        return asdict(self)


PRESETS: Dict[str, NRCConfig] = {
    "verify": NRCConfig(
        name="nrc-verify",
        grid=GridConfig(nr=32, ntheta=32, nz=8, r_max_km=256.0, azimuthal_truncation=8),
        model=ModelConfig(d_model=16, n_heads=4, n_layers=1, d_ff=24, n_cascade=1,
                          d_spectral=8, d_micro=6, n_movie_frames=3),
        train=TrainConfig(lr=3e-2, steps=40),
    ),
    "calibrate": NRCConfig(
        name="nrc-calibrate",
        grid=GridConfig(nr=18, ntheta=16, nz=5, r_max_km=192.0, azimuthal_truncation=6),
        model=ModelConfig(d_model=12, n_heads=4, n_layers=1, d_ff=18, n_cascade=1,
                          d_spectral=6, d_micro=5, n_movie_frames=4),
        train=TrainConfig(lr=6e-2, steps=12),
    ),
    "typhoon": NRCConfig(
        name="nrc-typhoon",
        grid=GridConfig(nr=256, ntheta=256, nz=64, r_max_km=512.0, azimuthal_truncation=64),
        model=ModelConfig(d_model=512, n_heads=16, n_layers=24, d_ff=2048, n_cascade=4,
                          d_spectral=128, d_micro=96, n_movie_frames=8),
    ),
    "global": NRCConfig(
        name="nrc-global",
        grid=GridConfig(nr=512, ntheta=512, nz=96, r_max_km=2048.0, azimuthal_truncation=128),
        model=ModelConfig(d_model=768, n_heads=24, n_layers=32, d_ff=3072, n_cascade=5,
                          d_spectral=192, d_micro=128, n_movie_frames=12),
    ),
}


def get_config(preset: str = "verify") -> NRCConfig:
    if preset not in PRESETS:
        raise KeyError(f"unknown preset {preset!r}; choose from {list(PRESETS)}")
    return PRESETS[preset]


STATE_VARIABLES: List[str] = [
    "u", "v", "w", "T", "qv", "qc", "qr", "qi", "tke",
    "ps", "sst", "z_ifc",
]

MICRO_VARIABLES: List[str] = [
    "dsd_n0w", "dsd_mu", "dsd_dm",   # raindrop-size-distribution (3-moment gamma)
    "ccn", "aer_fine_r", "aer_sigma", "aer_coarse_frac",
    "aer_ext_532", "aer_ang",
]

TURB_VARIABLES: List[str] = [
    "tke", "eps_diss", "stress_aniso", "km_z", "km_h", "kh", "kq", "richardson",
]

__all__ = ["NRCConfig", "GridConfig", "PhysicsConfig", "ModelConfig", "TrainConfig",
           "PRESETS", "get_config", "STATE_VARIABLES", "MICRO_VARIABLES", "TURB_VARIABLES"]
