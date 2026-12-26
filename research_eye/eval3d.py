"""One-shot evaluation of the 3-D reconstruction on the 2023-2024 test storms (H1-H4).  Inference only.
usage: python eval3d.py"""
import json, os
import numpy as np
import torch
from common import Data, HGT, WCMAX, block
from net import UNet

HERE = os.path.dirname(os.path.abspath(__file__))


def load(v):
    net = UNet()
    net.load_state_dict({k: a.float() for k, a in torch.load(f"{HERE}/weights/{v}_0.pt").items()})
    return net.eval()


def gprof(D, i):
    g = torch.from_numpy(D.flip(D.g, i)).float()
    return (g - 1).clamp(0) / 254 * WCMAX, g[:, 3] > 0          # values [B,12,48,48], validity (3-4 km level)


def recalibration(D, tr):
    S = np.zeros((12, 5))
    for b in range(0, len(tr), 64):
        i = tr[b:b + 64]
        t, m = D.targets(i)
        g, ok = gprof(D, i)
        w = (m[:, 0] * ok)[:, None].double()
        x, y = g.double(), t[:, :12].double()
        for k, a in enumerate((w.expand_as(x), w * x, w * y, w * x * x, w * x * y)):
            S[:, k] += a.sum((0, 2, 3)).numpy()
    n, sx, sy, sxx, sxy = S.T
    a = (n * sxy - sx * sy) / (n * sxx - sx ** 2 + 1e-9)
    return torch.tensor(a).float()[None, :, None, None], torch.tensor((sy - a * sx) / n).float()[None, :, None, None]


@torch.no_grad()
def main():
    torch.set_num_threads(2)
    D = Data()
    te = np.nonzero((D.split == 2) & D.radar)[0]
    tr = np.nonzero((D.split == 0) & D.radar)[0]
    nets = {v: load(v) for v in ("ir", "irmw", "dsd")}
    A, B = recalibration(D, tr)
    names = list(nets) + ["gprof", "gprof_cal", "zero"]
    per = {k: [] for k in names}                        # per-sample MSE, full radar swath
    com = {k: [] for k in names}                        # per-sample MSE, swath AND GPROF available
    lev = {k: np.zeros((12, 6)) for k in names}         # n, sx, sy, sxx, syy, sxy  (common pixels)
    csi = {k: np.zeros(3) for k in names}
    prof = {k: [] for k in names}
    rmw = {k: [] for k in names}
    prof_sid, dsd = [], np.zeros((3, 6))
    keep_full, keep_com = [], []
    r = np.hypot(*np.meshgrid((np.arange(48) - 23.5) * 6, (np.arange(48) - 23.5) * 6))
    rbin = (r // 12).astype(int)
    for b in range(0, len(te), 64):
        i = te[b:b + 64]
        t, m = D.targets(i)
        g, ok = gprof(D, i)
        out = {v: n(D.inputs(i, v)) for v, n in nets.items()}
        P = {v: o[:, :12].clamp(0, WCMAX) for v, o in out.items()}
        P["gprof"], P["gprof_cal"], P["zero"] = g, (A * g + B).clamp(0, WCMAX), torch.zeros_like(g)
        y = t[:, :12]
        for name, mask, store, keep in (("full", m[:, 0], per, keep_full), ("com", m[:, 0] * ok, com, keep_com)):
            n = mask.sum((1, 2))
            use = n >= 100
            keep += list(i[use.numpy()])
            for k in names:
                nl = 12 if name == "full" else 4
                e = (((P[k][:, :nl] - y[:, :nl]) ** 2) * mask[:, None]).sum((1, 2, 3)) / (nl * n + 1e-9)
                store[k] += e[use].tolist()
        w = (m[:, 0] * ok)[:, None].double()
        for k in names:
            x, yy = P[k].double(), y.double()
            for c, a in enumerate((w.expand_as(x), w * x, w * yy, w * x * x, w * yy * yy, w * x * yy)):
                lev[k][:, c] += a.sum((0, 2, 3)).numpy()
            thr = np.log1p(0.3)
            f, o, ww = P[k][:, 2] > thr, y[:, 2] > thr, w[:, 0] > 0
            csi[k] += [float((f & o & ww).sum()), float((f & ~o & ww).sum()), float((~f & o & ww).sum())]
        # inner swath: the drop-size-sensitive pair predicted by the dsd network
        o = out["dsd"]
        mi = m[:, 1][:, None] > 0
        ka_o, ku_o = t[:, 24:36] * 20, t[:, 36:48] * 20
        ka_p, ku_p = o[:, 24:36] * 20, o[:, 36:48] * 20
        for c, (p, q, sel) in enumerate(((ka_p, ka_o, mi.expand_as(ka_o)), (ku_p, ku_o, mi.expand_as(ku_o)),
                                         (ku_p - ka_p, ku_o - ka_o, mi & (ka_o > 18) & (ku_o > 18)))):
            x, q = p[sel].double(), q[sel].double()
            dsd[c] += [len(x), x.sum(), q.sum(), (x * x).sum(), (q * q).sum(), (x * q).sum()]
        # eyewall: azimuthal-mean 3 km water content of intense storms (common pixels)
        for j, s in enumerate(i):
            if D.meta[s, 0] < 96:
                continue
            mk = (m[j, 0] * ok[j]).numpy() > 0
            bins = [mk & (rbin == q) for q in range(8)]
            if min(bb.sum() / max((rbin == q).sum(), 1) for q, bb in enumerate(bins)) < 0.5:
                continue
            pr = {k: np.array([float(np.expm1(P[k][j, 2].numpy()[bb]).mean()) for bb in bins]) for k in names}
            tp = np.array([float(np.expm1(y[j, 2].numpy()[bb]).mean()) for bb in bins])
            for k in names:
                prof[k].append(float(np.abs(pr[k] - tp).mean()))
                rmw[k].append(float(abs(pr[k].argmax() - tp.argmax()) * 12))
            prof_sid.append(D.sid[s])

    def corr(s):
        n, sx, sy, sxx, syy, sxy = s.T
        return (sxy - sx * sy / n) / np.sqrt((sxx - sx ** 2 / n) * (syy - sy ** 2 / n) + 1e-12)

    per = {k: np.array(v) for k, v in per.items()}
    com = {k: np.array(v) for k, v in com.items()}
    sf, sc = D.sid[keep_full], D.sid[keep_com]
    res = {"gprof_levels_km": HGT[:4], "n_test_full": len(sf), "n_test_common": len(sc), "n_storms": int(len(np.unique(sf))), "heights_km": HGT}
    res["mse_full"] = {k: float(v.mean()) for k, v in per.items() if not k.startswith("gprof")}
    res["mse_common"] = {k: float(v.mean()) for k, v in com.items()}
    res["corr_by_level"] = {k: corr(lev[k][:4 if k.startswith("gprof") else 12]).round(4).tolist() for k in names if k != "zero"}
    res["rmse_by_level"] = {k: np.sqrt((s[:, 3] - 2 * s[:, 5] + s[:, 4]) / s[:, 0]).round(4).tolist() for k, s in ((k, v[:4 if k.startswith("gprof") else 12]) for k, v in lev.items())}
    res["csi_3km_0.3gm3"] = {k: float(c[0] / max(c.sum(), 1)) for k, c in csi.items()}
    res["H1_irmw_minus_ir"] = block(sf, per["irmw"] - per["ir"])
    res["H2_irmw_minus_gprofcal"] = block(sc, com["irmw"] - com["gprof_cal"])
    res["H2b_irmw_minus_gprofraw"] = block(sc, com["irmw"] - com["gprof"])
    res["H3_dsd_minus_irmw"] = block(sf, per["dsd"] - per["irmw"])
    res["dsd_minus_gprofcal"] = block(sc, com["dsd"] - com["gprof_cal"])
    ps = np.array(prof_sid)
    res["eyewall_n"] = len(ps)
    res["eyewall_profile_mae_gm3"] = {k: float(np.mean(v)) for k, v in prof.items()}
    res["eyewall_rmw_error_km"] = {k: float(np.mean(v)) for k, v in rmw.items()}
    for v in ("irmw", "dsd"):
        res[f"H4_{v}_minus_gprofcal"] = block(ps, np.array(prof[v]) - np.array(prof["gprof_cal"]))
    res["dsd_inner_swath_corr_Ka_Ku_DFR"] = corr(dsd).round(4).tolist()
    os.makedirs(f"{HERE}/results", exist_ok=True)
    json.dump(res, open(f"{HERE}/results/results_3d.json", "w"), indent=1)
    print(json.dumps(res))
    # example fields: the three most intense test storms with good radar coverage (chosen by label, not by skill)
    cand = [s for s in te if D.mask[s, 0].sum() > 1500]
    ex = np.sort(np.array(sorted(cand, key=lambda s: -D.meta[s, 0])[:3]))
    t, m = D.targets(ex)
    g, _ = gprof(D, ex)
    np.savez_compressed(f"{HERE}/results/examples.npz", name=D.name[ex], truth=t[:, :12].numpy().astype(np.float16),
                        mask=m[:, 0].numpy() > 0, gprof=g.numpy().astype(np.float16),
                        ir=nets["ir"](D.inputs(ex, "ir"))[:, :12].numpy().astype(np.float16),
                        dsd=nets["dsd"](D.inputs(ex, "dsd"))[:, :12].numpy().astype(np.float16),
                        irmw=nets["irmw"](D.inputs(ex, "irmw"))[:, :12].numpy().astype(np.float16))


if __name__ == "__main__":
    main()
