#!/usr/bin/env python3
"""Compare the renderer's estimator configurations in one scene, per region, at equal frames and at equal time.

configs (all full-image renders):
  legacy        : mode 1, hero wavelength only after the first glass vertex
  split         : mode 1 + wavelength splitting (reuse bit 4)
  LT            : mode 5, caustic channel by light tracing (PHOTONS per pixel per frame, default 2)
  LT + split    : mode 5 + wavelength splitting
Noise is RGB RMSE against a high-sample reference of the same scene. For every config: MSE ratio vs legacy at equal
frames, time ratio vs legacy, and equal-time ratio = MSE ratio x time ratio (below 1 = better than legacy at equal time).
The reference has its own noise, which pulls ratios toward 1. Wall times come from a shared software-Vulkan runner.

usage: scene_efficiency.py SCENE W H REF.pfm FRAMES[,FRAMES...] [render_bin] [spv]      (env PHOTONS=2)
"""
import importlib.util, math, os, struct, subprocess, sys, time

scene, W, H, ref_path = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
frame_list = [int(x) for x in sys.argv[5].split(",")]
render = sys.argv[6] if len(sys.argv) > 6 else "build/sr_render"
spv = sys.argv[7] if len(sys.argv) > 7 else "build/pathtrace.spv"
photons = os.environ.get("PHOTONS", "2")
os.environ["REGION_SCENE"] = str(scene)               # region masks follow the scene
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("rb", os.path.join(here, "region_bias.py"))
rb = importlib.util.module_from_spec(spec); spec.loader.exec_module(rb)

def read_rgb(path):
    with open(path, "rb") as f:
        magic = f.readline().strip(); w, h = map(int, f.readline().split()); scale = float(f.readline())
        assert magic == b"PF" and scale < 0 and (w, h) == (W, H), "bad PFM or size"
        data = struct.unpack(f"<{w*h*3}f", f.read(w * h * 12))
    img = [None] * (w * h)
    for r in range(h):
        y = h - 1 - r
        for x in range(w): img[y * w + x] = data[(r * w + x) * 3:(r * w + x) * 3 + 3]
    return img

labels = rb.build_masks(W, H)
regions = {n: [i for i, l in enumerate(labels) if l == n] for n in (rb.OBJ, "floor_near", "floor_far")}
ref = read_rgb(ref_path)
def rmse(img, idx):
    return math.sqrt(sum((img[i][c] - ref[i][c]) ** 2 for i in idx for c in range(3)) / (3 * len(idx)))

configs = [("legacy", "1", 0, "0"), ("split", "1", 4, "0"), ("LT", "5", 0, photons), ("LT+split", "5", 4, photons)]
rows = []
for fi, frames in enumerate(frame_list):
    res = {}
    for ci, (name, mode, reuse, ph) in enumerate(configs):
        off = 7_000_000 + 100_000 * fi + 10_000 * ci
        t0 = time.time()
        subprocess.run([render, mode, str(W), str(H), str(frames), spv, "e.ppm", "e.pfm", str(off), "0", str(reuse), ph, str(scene)],
                       check=True, stdout=subprocess.DEVNULL)
        dt = time.time() - t0
        img = read_rgb("e.pfm")
        res[name] = (dt, {n: rmse(img, idx) for n, idx in regions.items()})
    t0_, r0 = res["legacy"]
    for name, *_ in configs:
        dt, rr = res[name]
        for n in regions:
            mse = (rr[n] / r0[n]) ** 2
            rows.append((frames, name, n, rr[n], mse, dt / t0_, mse * dt / t0_))
            print(f"frames={frames:5d} {name:<9s} {n:<11s} RMSE={rr[n]:.5f}  MSE ratio={mse:.3f}  time x{dt / t0_:.2f}  equal-time={mse * dt / t0_:.3f}", flush=True)

summ = os.environ.get("GITHUB_STEP_SUMMARY")
if summ:
    with open(summ, "a") as f:
        f.write(f"### Estimator configurations, scene {scene} ({'diamond' if scene == 1 else 'prism'}), {W}x{H}, RGB RMSE vs reference "
                f"(light tracing: {photons} photons per pixel per frame)\n\n"
                "| frames | config | region | RMSE | MSE ratio vs legacy | time ratio | equal-time ratio |\n|---|---|---|---|---|---|---|\n")
        for frames, name, n, r, mse, tr, eq in rows:
            f.write(f"| {frames} | {name} | {n} | {r:.5f} | {mse:.3f} | {tr:.2f} | {eq:.3f} |\n")
        f.write("\nBelow 1 = better than legacy. The reference has its own noise, which pulls ratios toward 1; wall times are from a shared runner.\n")
