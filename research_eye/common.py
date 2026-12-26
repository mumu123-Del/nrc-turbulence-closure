"""Data consolidation and loading shared by the training / evaluation scripts."""
import glob, os, sys
import numpy as np
import torch

D = os.environ.get("EYE_DATA", "/tmp/w/packed")
HGT = [1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 13, 15]
WCMAX = float(np.log1p(25))


def consolidate(src, dst):
    files = sorted(glob.glob(f"{src}/*.npz"))
    os.makedirs(dst, exist_ok=True)
    n = len(files)
    mm = lambda k, s, t: np.lib.format.open_memmap(f"{dst}/{k}.npy", "w+", t, (n,) + s)
    X, Y = mm("x", (14, 48, 48), np.uint8), mm("y", (4, 12, 48, 48), np.uint8)
    M, G = mm("mask", (2, 48, 48), bool), mm("gprof", (12, 48, 48), np.uint8)
    meta, times, names = np.zeros((n, 16)), np.zeros(n, np.int64), []
    for i, f in enumerate(files):
        d = np.load(f)
        X[i], Y[i], M[i], G[i] = d["x"], d["y"], d["mask"], d["gprof"]
        meta[i], times[i] = d["meta"], d["time"]
        names.append(os.path.basename(f)[:-4])
    np.savez_compressed(f"{dst}/meta.npz", meta=meta, time=times, name=np.array(names))
    print("consolidated", n)


class Data:
    def __init__(self, d=D):
        self.x, self.y = np.load(f"{d}/x.npy", mmap_mode="r"), np.load(f"{d}/y.npy", mmap_mode="r")
        self.mask, self.g = np.load(f"{d}/mask.npy", mmap_mode="r"), np.load(f"{d}/gprof.npy", mmap_mode="r")
        m = np.load(f"{d}/meta.npz")
        self.meta, self.time, self.name = m["meta"], m["time"], m["name"]
        self.sid = np.array([s.split("_")[2] for s in self.name])
        self.year = np.array([int(s[-4:]) for s in self.sid])
        self.split = np.where(self.year <= 2021, 0, np.where(self.year == 2022, 1, 2))
        self.radar = np.array([self.mask[i, 0].sum() for i in range(len(self.name))]) >= 200
        self.lat = self.meta[:, 2]

    def flip(self, a, i):
        """mirror southern-hemisphere storms (north-south) so all cyclones rotate the same way"""
        a = np.array(a[i])
        south = self.lat[i] < 0
        a[south] = a[south, ..., ::-1, :]
        return a

    def inputs(self, i, variant):
        u = torch.from_numpy(self.flip(self.x, i)).float()
        valid = (u > 0).float()
        v = ((u - 1) / 254 - 0.5) * 4 * valid
        if variant == "ir":
            v[:, 1:], valid[:, 1:] = 0, 0
        c = (torch.arange(48) - 23.5) * 6 / 100
        r = torch.sqrt(c[None, :] ** 2 + c[:, None] ** 2).expand(len(i), 1, 48, 48)
        lat = torch.from_numpy(np.abs(self.lat[i]) / 45).float()[:, None, None, None].expand(-1, 1, 48, 48)
        return torch.cat([v, valid, r, lat], 1)

    def targets(self, i):
        y = torch.from_numpy(self.flip(self.y, i)).float()
        t = torch.cat([y[:, 0] / 255 * WCMAX, y[:, 1] / 80, y[:, 2] / 80, y[:, 3] / 80], 1)   # dBZ/20
        m = torch.from_numpy(self.flip(self.mask, i)).float()
        return t, m


def block(ci, stat):
    """storm-block bootstrap of the mean of a per-sample statistic"""
    ids, inv = np.unique(ci, return_inverse=True)
    s, n = np.bincount(inv, stat), np.bincount(inv)
    pick = np.random.default_rng(0).integers(0, len(ids), (5000, len(ids)))
    b = s[pick].sum(1) / n[pick].sum(1)
    return [float(stat.mean()), float(np.quantile(b, .025)), float(np.quantile(b, .975))]


if __name__ == "__main__":
    consolidate(sys.argv[1], sys.argv[2])
