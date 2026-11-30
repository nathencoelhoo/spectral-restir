#!/usr/bin/env python3
"""Wavelength splitting vs the legacy hero-only continuation in the base path tracer (mode 1), per region.

legacy : at the first glass vertex the three companion wavelengths are dropped; the hero continues alone.
split  : (pc.reuse bit 4) each of the four stratified wavelengths continues as its own path from the first glass vertex.
Both are rendered at the same frame counts and compared with ref.pfm (mode 1 legacy, 8192 frames, independent seeds).
Noise is the RMSE over RGB, per region. MSE ratio = MSE(split) / MSE(legacy) at equal frames; the time ratio is
split wall time / legacy wall time; equal-time ratio = MSE ratio * time ratio (below 1 = splitting wins at equal time).
The reference has its own noise, which pulls ratios toward 1. Wall times come from a shared software-Vulkan runner.

usage: split_efficiency.py [render_bin] [spv]
"""
import importlib.util, math, os, struct, subprocess, sys, time

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("rb", os.path.join(here, "region_bias.py"))
rb = importlib.util.module_from_spec(spec); spec.loader.exec_module(rb)
render = sys.argv[1] if len(sys.argv) > 1 else "build/sr_render"
spv = sys.argv[2] if len(sys.argv) > 2 else "build/pathtrace.spv"
W, H = 256, 192

def read_rgb(path):
    with open(path, "rb") as f:
        magic = f.readline().strip(); w, h = map(int, f.readline().split()); scale = float(f.readline())
        assert magic == b"PF" and scale < 0 and (w, h) == (W, H)
        data = struct.unpack(f"<{w*h*3}f", f.read(w * h * 12))
    img = [None] * (w * h)
    for r in range(h):                                   # file rows run bottom-to-top
        y = h - 1 - r
        for x in range(w): img[y * w + x] = data[(r * w + x) * 3:(r * w + x) * 3 + 3]
    return img

labels = rb.build_masks(W, H)
regions = {n: [i for i, l in enumerate(labels) if l == n] for n in ("prism_bbox", "floor_near", "floor_far")}
ref = read_rgb("ref.pfm")

def rmse(img, idx):
    se = sum((img[i][c] - ref[i][c]) ** 2 for i in idx for c in range(3))
    return math.sqrt(se / (3 * len(idx)))

configs = [("legacy", 0), ("split", 4)]
rows = []
for fi, frames in enumerate((64, 256, 1024)):
    res = {}
    for ci, (name, reuse) in enumerate(configs):
        off = 5_000_000 + 100_000 * fi + 10_000 * ci
        t0 = time.time()
        subprocess.run([render, "1", str(W), str(H), str(frames), spv, "s.ppm", "s.pfm", str(off), "0", str(reuse), "0"],
                       check=True, stdout=subprocess.DEVNULL)
        dt = time.time() - t0
        img = read_rgb("s.pfm")
        res[name] = (dt, {n: rmse(img, idx) for n, idx in regions.items()})
    tl, ts = res["legacy"][0], res["split"][0]
    for n in regions:
        a, b = res["legacy"][1][n], res["split"][1][n]
        mse = (b * b) / (a * a)
        rows.append((frames, n, a, b, mse, ts / tl, mse * ts / tl))
        print(f"frames={frames:5d} {n:<11s} RMSE legacy={a:.5f} split={b:.5f}  MSE ratio={mse:.3f}  time x{ts / tl:.2f}  equal-time ratio={mse * ts / tl:.3f}", flush=True)

summ = os.environ.get("GITHUB_STEP_SUMMARY")
if summ:
    with open(summ, "a") as f:
        f.write("### Wavelength splitting vs hero-only after the first glass vertex (mode 1, 256x192, RGB RMSE vs reference)\n\n"
                "| frames | region | RMSE legacy | RMSE split | MSE ratio (below 1 = split wins) | time ratio | equal-time ratio |\n|---|---|---|---|---|---|---|\n")
        for frames, n, a, b, mse, tr, eq in rows:
            f.write(f"| {frames} | {n} | {a:.5f} | {b:.5f} | {mse:.3f} | {tr:.2f} | {eq:.3f} |\n")
        f.write("\nThe reference has its own noise, which pulls ratios toward 1; wall times are from a shared software-Vulkan runner.\n")
