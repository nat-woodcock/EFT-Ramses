"""fv_vertex_avg_grad vs the average of the 8 vertex gradients (Eq. gradB of the note) of the centre cell."""
import itertools, subprocess, numpy as np
rng = np.random.default_rng(2); n = 100; rows, ref = [], []
for t in range(n):
    h = 10 ** rng.uniform(-3, 0); b = rng.normal(size=(3, 3, 3))             # b[ix+1, iy+1, iz+1]
    rows.append(repr(float(h)) + " " + " ".join(repr(float(b[ix + 1, iy + 1, iz + 1])) for iz in (-1, 0, 1) for iy in (-1, 0, 1) for ix in (-1, 0, 1)))
    g = np.zeros(3)
    for s in itertools.product((0, 1), repeat=3):          # vertex c+s of the centre cell c = (1,1,1) in block indices
        v = np.array(s) + 1                                  # vertex index in "cell-corner" units: cells v-s' around it
        for a in range(3):
            acc = 0.0
            for sp in itertools.product((0, 1), repeat=3):
                if sp[a]: continue
                c1 = tuple(v - np.array(sp)); c0 = list(c1); c0[a] -= 1
                acc += b[c1] - b[tuple(c0)]
            g[a] += acc / (4 * h) / 8
    ref.append(g)
out = subprocess.run(["./drv"], input=f"{n}\n" + "\n".join(rows) + "\n", capture_output=True, text=True, check=True).stdout
got = np.array([[float(x) for x in l.split()] for l in out.split("\n") if l.strip()])
print("max rel. error vs average of the 8 vertex gradients:", np.abs(got - np.array(ref)).max() / np.abs(np.array(ref)).max())
