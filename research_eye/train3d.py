"""3-D reconstruction training.  Only train (<=2021) and validation (2022) data are touched here.
usage: python train3d.py variant seed [epochs] [minutes]     variant: ir | irmw | dsd"""
import os, sys, time
import numpy as np
import torch
from common import Data
from net import UNet

HERE = os.path.dirname(os.path.abspath(__file__))


def loss_terms(p, t, m):
    mean = lambda a, b, mk: (((a - b) ** 2) * mk[:, None]).sum() / (mk.sum() * a.shape[1] + 1)
    return [mean(p[:, k * 12:(k + 1) * 12], t[:, k * 12:(k + 1) * 12], m[:, 0 if k < 2 else 1]) for k in range(4)]


def main(variant, seed, epochs=24, minutes=12.0):
    torch.set_num_threads(int(os.environ.get("THREADS", 2)))
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    D = Data()
    tr = np.nonzero((D.split == 0) & D.radar)[0]
    va = np.nonzero((D.split == 1) & D.radar)[0]
    net = UNet()
    opt = torch.optim.AdamW(net.parameters(), 1.5e-3, weight_decay=0.02)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, 1.5e-3, total_steps=epochs * (len(tr) // 32), pct_start=0.1)
    print(variant, seed, "train", len(tr), "val", len(va), sum(p.numel() for p in net.parameters()), flush=True)
    best, t0 = 1e9, time.time()
    for ep in range(epochs):
        net.train()
        perm = rng.permutation(tr)
        tot = 0
        for b in range(len(tr) // 32):
            i = np.sort(perm[b * 32:(b + 1) * 32])
            x = D.inputs(i, variant)
            t, m = D.targets(i)
            k = int(rng.integers(4))
            x, t, m = (torch.rot90(a, k, (2, 3)) for a in (x, t, m))
            L = loss_terms(net(x), t, m)
            loss = L[0] + 0.3 * L[1]
            if variant == "dsd":
                loss = loss + 0.1 * (L[2] + L[3])
            opt.zero_grad()
            loss.backward()
            opt.step()
            sch.step()
            tot += float(L[0].detach())
        net.eval()
        with torch.no_grad():
            s, n = 0, 0
            for b in range(0, len(va), 64):
                i = va[b:b + 64]
                t, m = D.targets(i)
                p = net(D.inputs(i, variant))
                per = (((p[:, :12] - t[:, :12]) ** 2) * m[:, :1]).sum((1, 2, 3)) / (12 * m[:, 0].sum((1, 2)))
                s, n = s + float(per.sum()), n + len(i)
        v = s / n
        if v < best:
            best = v
            torch.save({k: a.half() for k, a in net.state_dict().items()}, f"{HERE}/weights/{variant}_{seed}.pt")
        print(f"ep {ep} train {tot / (len(tr) // 32):.5f} val {v:.5f} t {time.time() - t0:.0f}s", flush=True)
        if time.time() - t0 > minutes * 60:
            break
    print("BEST", variant, seed, best)


if __name__ == "__main__":
    a = sys.argv
    main(a[1], int(a[2]), *(int(a[3]),) if len(a) > 3 else (), *(float(a[4]),) if len(a) > 4 else ())
