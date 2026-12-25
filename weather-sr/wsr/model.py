"""NCTE: Null-space Conservative Terrain-response Ensemble downscaler.

Components (each can be switched off for ablation):
  constrain  outputs satisfy coarsen(y) == coarse input exactly
  prior      residual is learned on top of a closed-form per-pixel regression
  dtr        "dynamic terrain response": flow-dependent coefficients predicted on a
             coarser grid multiply high-resolution static/orographic fields
  noise      stochastic members (spatial noise + global FiLM noise), CRPS trained
"""
import torch
import torch.nn as nn
import torch.nn.functional as F

from .ops import FACTOR, project, project_smooth, smooth_up

N_VARS, N_BASIS, Z_DIM, N_NOISE = 4, 5, 16, 8


class Block(nn.Module):
    def __init__(self, width, dilation, noise):
        super().__init__()
        self.a = nn.Conv2d(width, width, 3, padding=dilation, dilation=dilation)
        self.b = nn.Conv2d(width, width, 3, padding=1)
        nn.init.zeros_(self.b.weight)
        nn.init.zeros_(self.b.bias)
        self.film = nn.Linear(Z_DIM, 2 * width) if noise else None
        if noise:
            nn.init.normal_(self.film.weight, std=0.02)
            nn.init.zeros_(self.film.bias)

    def forward(self, x, z):
        h = self.a(F.gelu(x))
        if self.film is not None:
            g, s = self.film(z)[:, :, None, None].chunk(2, 1)
            h = h * (1 + g) + s
        return x + self.b(F.gelu(h))


class Downscaler(nn.Module):
    def __init__(self, constrain=True, prior=True, dtr=True, noise=False, width=48,
                 dilations=(1, 2, 4, 1, 2, 4), smooth=False):
        super().__init__()
        self.config = dict(constrain=constrain, prior=prior, dtr=dtr, noise=noise,
                           width=width, dilations=list(dilations), smooth=smooth)
        self.smooth = smooth
        self.constrain, self.prior, self.dtr, self.noise = constrain, prior, dtr, noise
        # base(4) + static(7) + time(4) + upslope(1) + prior(4), folded 2x2
        self.stem = nn.Conv2d((4 + 7 + 4 + 1 + 4) * 4, width, 3, padding=1)
        if noise:
            self.noise_in = nn.Conv2d(N_NOISE, width, 3, padding=1)
        self.blocks = nn.ModuleList(Block(width, d, noise) for d in dilations)
        self.head = nn.Conv2d(width, N_VARS * 4, 3, padding=1)
        nn.init.zeros_(self.head.weight)
        nn.init.zeros_(self.head.bias)
        if dtr:
            self.coef = nn.Conv2d(width, N_VARS * N_BASIS, 3, padding=1)
            nn.init.zeros_(self.coef.weight)
            nn.init.zeros_(self.coef.bias)

    def forward(self, coarse_n, base_n, static, tfeat, prior_res, w, res_std):
        """All fields are in normalised units; residuals are in units of res_std.

        coarse_n (B,4,h,w)  base_n, prior_res (B,4,H,W)  static (B,7,H,W)
        tfeat (B,4,H,W)     w (B,1,H,1)                  res_std (1,4,1,1)
        """
        B, _, H, W = base_n.shape
        dzdx, dzdy = static[:, 4:5], static[:, 5:6]
        upslope = (base_n[:, 1:2] * dzdx + base_n[:, 2:3] * dzdy) * 4
        if not self.prior:
            prior_res = torch.zeros_like(prior_res)
        x = torch.cat([base_n, static, tfeat, upslope, prior_res], 1)
        h = self.stem(F.pixel_unshuffle(x, 2))
        z = None
        if self.noise:
            z = torch.randn(B, Z_DIM)
            eps = torch.randn(B, N_NOISE, H // FACTOR, W // FACTOR)
            h = h + self.noise_in(F.interpolate(eps, size=h.shape[-2:], mode="bilinear",
                                                align_corners=False))
        for blk in self.blocks:
            h = blk(h, z)
        h = F.gelu(h)
        r = F.pixel_shuffle(self.head(h), 2)
        if self.dtr:
            a = F.interpolate(self.coef(h), scale_factor=2, mode="bilinear", align_corners=False)
            a = a.view(B, N_VARS, N_BASIS, H, W)
            phi = torch.cat([static[:, 1:2] * 3, static[:, 3:4], dzdx * 6, dzdy * 6,
                             upslope * 3], 1)
            r = r + (a * phi[:, None]).sum(2)
        y = base_n + (prior_res + r) * res_std
        if self.constrain:
            y = (project_smooth if self.smooth else project)(y, coarse_n, w)
        return y


def base_field(coarse_n):
    return smooth_up(coarse_n)
