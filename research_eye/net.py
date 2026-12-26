"""Small residual U-Net: 2-D multi-channel satellite view -> 3-D (12 height levels) storm structure."""
import torch
import torch.nn as nn
import torch.nn.functional as F


class Block(nn.Module):
    def __init__(s, i, o):
        super().__init__()
        s.a, s.b = nn.Conv2d(i, o, 3, 1, 1), nn.Conv2d(o, o, 3, 1, 1)
        s.n1, s.n2 = nn.GroupNorm(8, o), nn.GroupNorm(8, o)
        s.skip = nn.Identity() if i == o else nn.Conv2d(i, o, 1)

    def forward(s, x):
        h = F.silu(s.n1(s.a(x)))
        return F.silu(s.n2(s.b(h)) + s.skip(x))


class UNet(nn.Module):
    def __init__(s, cin=30, c=24, out=48):
        super().__init__()
        s.stem = nn.Conv2d(cin * 4, c, 3, 1, 1)         # work at 24x24, restore 48x48 with pixel shuffle
        s.e1, s.e2, s.e3, s.e4 = Block(c, c), Block(c, 2 * c), Block(2 * c, 4 * c), Block(4 * c, 4 * c)
        s.d3, s.d2, s.d1 = Block(8 * c, 2 * c), Block(4 * c, c), Block(2 * c, c)
        s.head = nn.Conv2d(c, out * 4, 3, 1, 1)
        nn.init.constant_(s.head.bias, 0.1)

    def encode(s, x):
        a = s.e1(s.stem(F.pixel_unshuffle(x, 2)))
        b = s.e2(F.avg_pool2d(a, 2))
        d = s.e3(F.avg_pool2d(b, 2))
        return a, b, d, s.e4(F.avg_pool2d(d, 2))

    def forward(s, x):
        a, b, d, z = s.encode(x)
        up = lambda t: F.interpolate(t, scale_factor=2, mode="nearest")
        h = s.d3(torch.cat([up(z), d], 1))
        h = s.d2(torch.cat([up(h), b], 1))
        h = s.d1(torch.cat([up(h), a], 1))
        return F.pixel_shuffle(s.head(h), 2)


def pooled(z):
    """[B,C,3,3] bottleneck -> storm core, whole-domain mean and max"""
    return torch.cat([z[:, :, 1, 1], z.mean((2, 3)), z.amax((2, 3))], 1)
