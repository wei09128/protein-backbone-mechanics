"""New Figure 1 (TC-S16; reviewer items TC-R1.2, TC-R2.3): definitions.
A  backbone geometry: phi, psi (torsions), omega, tau (N-CA-C angle)
B  four-corner finite contrast and its relation to the mixed second derivative
C  why the contrast isolates coupling: an additive response gives C = 0, a coupled one does not (illustrative surfaces)
D  sampling matching, drawn with the real alanine residues in the four alpha corner windows (D002 + D004 via atlas_prepared)
Writes paper/figures/Figure1_definitions.{png,pdf} and results/fig1_window_counts.csv (counts shown in panel D).
Usage: python -I fig1_definitions.py ATLAS_PREPARED_CSV_GZ TC_DIR
"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Arc, Rectangle, FancyBboxPatch

atlas, tc = sys.argv[1], sys.argv[2]
BLUE, ORANGE, GREEN, GREY, INK = '#0072B2', '#D55E00', '#009E73', '#8c8c8c', '#222222'
plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10})
fig = plt.figure(figsize=(16.5, 4.5))
gs = fig.add_gridspec(1, 4, width_ratios=[1.25, 1.0, 1.0, 1.25], wspace=0.32, left=0.02, right=0.985, top=0.85, bottom=0.17)

def title(ax, t):
    ax.set_title(t, loc='left', fontweight='bold')

# ---------------- A: geometry
ax = fig.add_subplot(gs[0]); title(ax, 'A  Backbone geometry')
P = {'CA0': (0.2, 1.75), 'C0': (1.1, 1.2), 'O0': (1.1, 0.35), 'N': (2.0, 1.75), 'CA': (2.9, 1.2), 'CB': (2.9, 0.3),
     'C': (3.8, 1.75), 'O': (3.8, 2.65), 'N1': (4.7, 1.2), 'CA1': (5.6, 1.75)}
bonds = [('CA0', 'C0'), ('C0', 'N'), ('N', 'CA'), ('CA', 'C'), ('C', 'N1'), ('N1', 'CA1'), ('CA', 'CB')]
for a, b in bonds:
    ax.plot(*zip(P[a], P[b]), c=INK, lw=2.2, solid_capstyle='round')
for a, b in [('C0', 'O0'), ('C', 'O')]:
    (x1, y1), (x2, y2) = P[a], P[b]
    for dx in (-0.06, 0.06):
        ax.plot([x1 + dx, x2 + dx], [y1, y2], c=INK, lw=2.0)
lab = {'CA0': 'Cα(i−1)', 'C0': 'C', 'O0': 'O', 'N': 'N', 'CA': 'Cα', 'CB': 'Cβ', 'C': 'C', 'O': 'O', 'N1': 'N', 'CA1': 'Cα(i+1)'}
col = {'N': BLUE, 'N1': BLUE, 'O0': ORANGE, 'O': ORANGE}
for k, (x, y) in P.items():
    ax.text(x, y, lab[k], ha='center', va='center', fontsize=11, color=col.get(k, INK),
            bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none'))
ax.add_patch(Arc(P['CA'], 0.9, 0.9, theta1=30, theta2=150, color=GREEN, lw=2.2))
ax.text(2.9, 1.78, 'τ', color=GREEN, ha='center', fontsize=14, fontweight='bold')
ax.text(2.45, 1.95, 'φ', color=BLUE, ha='center', fontsize=14, fontweight='bold')
ax.text(3.35, 1.95, 'ψ', color=ORANGE, ha='center', fontsize=14, fontweight='bold')
ax.text(1.55, 1.95, 'ω', color=INK, ha='center', fontsize=13)
ax.text(2.9, -0.35, 'φ: C(i−1)–N–Cα–C   ψ: N–Cα–C–N(i+1)\nτ: N–Cα–C valence angle (schematic projection)', ha='center', va='top', fontsize=9)
ax.set_xlim(-0.2, 6.0); ax.set_ylim(-0.9, 3.0); ax.axis('off')

# ---------------- B: stencil
ax = fig.add_subplot(gs[1]); title(ax, 'B  Four-corner finite contrast')
D = 10
for sx in (1, -1):
    for sy in (1, -1):
        sign = '+' if sx * sy > 0 else '−'
        c = BLUE if sign == '+' else ORANGE
        ax.add_patch(plt.Circle((sx * D, sy * D), 2.6, fc='white', ec=c, lw=2))
        ax.text(sx * D, sy * D, sign, ha='center', va='center', fontsize=16, color=c, fontweight='bold')
        ax.text(sx * D, sy * D - 4.4 * (1 if sy > 0 else -1) * -1, f"τ{'+' if sx > 0 else '−'}{'+' if sy > 0 else '−'}",
                ha='center', va='center', fontsize=9)
ax.plot(0, 0, 'o', c=INK, ms=5, zorder=5); ax.text(-1.2, -2.8, '(φ₀, ψ₀)', fontsize=9, ha='right')
ax.annotate('', xy=(D - 2.8, 0), xytext=(0.6, 0), arrowprops=dict(arrowstyle='->', color=GREY, lw=1.2))
ax.text(D / 2 - 1, 1.3, 'Δ = 10°', ha='center', fontsize=9, color=GREY)
ax.axhline(0, c='#cccccc', lw=0.8, zorder=0); ax.axvline(0, c='#cccccc', lw=0.8, zorder=0)
ax.set_xlim(-19, 19); ax.set_ylim(-19, 19); ax.set_aspect('equal')
ax.set_xlabel('Δφ from centre (°; 0 = φ₀)'); ax.set_ylabel('Δψ from centre (°; 0 = ψ₀)')
ax.set_xticks([-10, 0, 10]); ax.set_yticks([-10, 0, 10])
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
ax.text(0, -27.5, r'$C=\frac{\tau_{++}-\tau_{+-}-\tau_{-+}+\tau_{--}}{4}=\Delta^{2}\,\frac{\partial^{2}\tau}{\partial\varphi\,\partial\psi}+O(\Delta^{4})$',
        ha='center', va='top', fontsize=11)

# ---------------- C: additive vs coupled
sub = gs[2].subgridspec(2, 1, hspace=0.55)
g = np.linspace(-15, 15, 61); PP, SS = np.meshgrid(g, g)
r = np.radians
surfaces = [('additive: τ = f(φ) + g(ψ)', 112 + 1.2 * np.sin(r(3 * PP)) + 0.04 * SS),
            ('coupled: adds a φ×ψ term', 112 + 1.2 * np.sin(r(3 * PP)) + 0.04 * SS + 0.0015 * PP * SS)]
for n, (lbl, Z) in enumerate(surfaces):
    a = fig.add_subplot(sub[n])
    if n == 0:
        a.text(-0.02, 1.32, 'C  What C detects', transform=a.transAxes, fontweight='bold', fontsize=11, ha='left')
    a.contourf(PP, SS, Z, levels=14, cmap='viridis')
    a.contour(PP, SS, Z, levels=14, colors='white', linewidths=0.4, alpha=0.6)
    f = lambda x, y: np.interp(0, [0], [0]) if False else None
    val = {}
    for sx in (1, -1):
        for sy in (1, -1):
            x, y = sx * D, sy * D
            z = 112 + 1.2 * np.sin(r(3 * x)) + 0.04 * y + (0.0015 * x * y if n else 0)
            val[(sx, sy)] = z
            a.plot(x, y, 'o', mfc='white', mec='k', ms=6)
    C = (val[(1, 1)] - val[(1, -1)] - val[(-1, 1)] + val[(-1, -1)]) / 4
    a.set_title(f'{lbl}:  C = {C:+.2f}°', fontsize=9, loc='left')
    a.set_xticks([-10, 0, 10]); a.set_yticks([-10, 0, 10]); a.tick_params(labelsize=8)
    a.set_ylabel('Δψ (°; 0 = ψ₀)', fontsize=9)
    if n == 1:
        a.set_xlabel('Δφ (°; 0 = φ₀); illustrative surfaces, colour = τ', fontsize=9)

# ---------------- D: matching on real alanine residues (alpha region)
ax = fig.add_subplot(gs[3]); title(ax, 'D  Sampling matching (α, alanine)')
at = pd.read_csv(atlas, usecols=['pdb_id', 'resname', 'phi', 'psi'])
at = at[at.resname == 'ALA']
p0, s0 = -60.0, -40.0
rng = np.random.default_rng(20261201)
rows = []
for cp in (10, -10):
    for cs in (10, -10):
        pc, sc = p0 + cp, s0 + cs
        m = (at.phi >= pc - 5) & (at.phi < pc + 5) & (at.psi >= sc - 5) & (at.psi < sc + 5)
        w = at[m]
        rows.append(dict(region='alpha', offset_phi=cp, offset_psi=cs, residues=len(w), pdb_entries=w.pdb_id.nunique()))
        show = w.sample(n=min(400, len(w)), random_state=1)
        ax.scatter(show.phi, show.psi, s=3, c=BLUE, alpha=0.35, lw=0, zorder=2)
        ax.add_patch(Rectangle((pc - 5, sc - 5), 10, 10, fill=False, ec=INK, lw=1.2, zorder=3))
        gx, gy = np.meshgrid(pc - 5 + 2.5 * np.arange(5), sc - 5 + 2.5 * np.arange(5))
        ax.plot(gx.ravel(), gy.ravel(), 's', ms=3, mfc='white', mec=GREY, mew=0.8, zorder=4)
        ax.text(pc, sc + 5.8, f"{'+' if cp > 0 else '−'}{'+' if cs > 0 else '−'}: {len(w):,} res / {w.pdb_id.nunique():,} PDB",
                ha='center', fontsize=8)
ax.plot(p0, s0, 'o', c=INK, ms=5, zorder=5)
ax.set_xlim(-81, -39); ax.set_ylim(-58, -18); ax.set_aspect('equal')
ax.set_xlabel('φ (°)'); ax.set_ylabel('ψ (°)')
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
pd.DataFrame(rows).to_csv(f'{tc}/results/fig1_window_counts.csv', index=False)
fig.savefig(f'{tc}/paper/figures/Figure1_definitions.png', dpi=300)
fig.savefig(f'{tc}/paper/figures/Figure1_definitions.pdf')
print(pd.DataFrame(rows).to_string(index=False))
