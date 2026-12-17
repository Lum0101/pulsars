import glob, math, re
import numpy as np
import matplotlib.pyplot as plt

files = sorted(glob.glob("profiles/profile_k*_h*.csv"))
if not files:
    raise SystemExit("No profile_k*_h*.csv found (run ./fold first)")

ncols = min(3, len(files))
nrows = math.ceil(len(files) / ncols)
fig, axes = plt.subplots(nrows, ncols, figsize=(4.5 * ncols, 3 * nrows),
                         squeeze=False, sharex=True)

for ax, path in zip(axes.flat, files):
    b, v = np.loadtxt(path, delimiter=",", unpack=True)
    k, h = re.search(r"k(\d+)_h(\d+)", path).groups()
    ax.plot(b, v, lw=1)
    ax.set_title(f"k={k}, h={h}", fontsize=10)
    ax.set_xlabel("bin")
    ax.set_ylabel("amplitude moyenne")
    ax.grid(alpha=0.3)

# Hide unused cells
for ax in list(axes.flat)[len(files):]:
    ax.set_visible(False)

fig.tight_layout()
plt.show()
