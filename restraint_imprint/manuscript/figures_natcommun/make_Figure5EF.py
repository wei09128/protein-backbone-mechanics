import json, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from PIL import Image
R = json.load(open('/home/claude/refres/pbm_atomic_referee.20261117_1008/ATOMIC_REFEREE_RESULT.json'))
C = json.load(open('/home/claude/arcres/pbm_atomic_referee_complete.20261117_1129/ATOMIC_REFEREE_COMPLETENESS.json'))
T = ['ACN', 'OCN', 'ACO']; LAB = {'ACN': 'Cα–C–N', 'OCN': 'O–C–N', 'ACO': 'Cα–C–O'}
V2, V3, INK, MUTED, GRID, BLUE, GRAY = '#D2652D', '#6B4FA0', '#222222', '#555555', '#E6E6E6', '#2A7AD5', '#8C8C8C'
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11, 'axes.edgecolor': '#888888', 'axes.labelcolor': MUTED,
                     'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.spines.top': False, 'axes.spines.right': False})
fig = plt.figure(figsize=(18.012, 4.2), dpi=250)
gs = fig.add_gridspec(1, 2, left=0.045, right=0.985, bottom=0.2, top=0.86, wspace=0.16)
# ---------- E
ax = fig.add_subplot(gs[0]); x = np.arange(3)
for i, t in enumerate(T):
    p = R['primary_flat'][t]; A = p['A_flat_on_CDL']; lo, hi = A['ci95']
    ax.errorbar(i, A['slope'], yerr=[[A['slope'] - lo], [hi - A['slope']]], fmt='o', ms=10, color=INK, ecolor=INK, elinewidth=2, capsize=0, zorder=3)
    ax.plot(i - 0.22, p['library_amplitude_on_CDL']['v2'], marker='s', ms=10, color=V2, ls='none', zorder=3, mec='white', mew=1.5)
    ax.plot(i + 0.22, p['library_amplitude_on_CDL']['v3'], marker='D', ms=10, color=V3, ls='none', zorder=3, mec='white', mew=1.5)
    if i == 0:
        ax.annotate('v2 (deposit average)', (i - 0.22, p['library_amplitude_on_CDL']['v2']), xytext=(-8, -20), textcoords='offset points', ha='center', fontsize=9.5, color=MUTED)
        ax.annotate('v3 (de-imprinted)', (i + 0.22, p['library_amplitude_on_CDL']['v3']), xytext=(30, -22), textcoords='offset points', ha='center', fontsize=9.5, color=MUTED)
        ax.annotate('floor in crystals', (i, A['slope']), xytext=(-14, -4), textcoords='offset points', ha='right', va='center', fontsize=9.5, color=INK)
ax.axhline(1.0, color='#999999', ls='--', lw=1.2, zorder=1); ax.text(2.42, 1.005, 'CDL = 1', fontsize=9.5, color=MUTED, va='bottom', ha='right')
ax.set_xticks(x, [LAB[t] for t in T]); ax.set_xlim(-0.6, 2.6); ax.set_ylim(0.4, 1.15)
ax.set_ylabel('amplitude of the φ/ψ pattern (CDL units)'); ax.yaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
ax.set_title('Crystals carry more pattern than the deposit average', loc='left', fontsize=12.5, color=INK)
ax.text(-0.075, 1.07, 'E', transform=ax.transAxes, fontsize=15, fontweight='bold', color=INK)
ax.text(0.5, 0.40, 'flat-library deposits ≤1.0 Å: 224 structures, 223 groups; v2 too weak for all three angles (Holm p < 0.0001)',
        transform=ax.transAxes, ha='center', va='bottom', fontsize=9, color=MUTED)
# ---------- F
ax = fig.add_subplot(gs[1])
strata = [('flat libraries (primary)', R['primary_flat'], INK, 'o', True), ('held out by sequence (21)', R['sensitivity_held_out_only'], INK, 'o', False),
          ('other programs (27)', C['other']['result'], GRAY, 'o', True), ('PHENIX post-default, CDL-refined (60)', R['secondary']['PHENIX_post'], BLUE, '^', True)]
off = np.linspace(-0.27, 0.27, 4)
for i, t in enumerate(T):
    v2 = R['primary_flat'][t]['library_amplitude_on_CDL']['v2']; v3 = R['primary_flat'][t]['library_amplitude_on_CDL']['v3']
    ax.hlines(v2, i - 0.38, i + 0.38, color=V2, lw=2, zorder=1); ax.hlines(v3, i - 0.38, i + 0.38, color=V3, lw=2, zorder=1)
    for k, (name, src, col, mk, filled) in enumerate(strata):
        A = src[t]['A_flat_on_CDL']; lo, hi = A['ci95']
        ax.errorbar(i + off[k], A['slope'], yerr=[[A['slope'] - lo], [hi - A['slope']]], fmt=mk, ms=8, color=col, mfc=(col if filled else 'white'),
                    mew=1.8, ecolor=col, elinewidth=1.8, capsize=0, zorder=3, label=(name if i == 0 else None))
ax.plot([], [], color=V2, lw=2, label='v2 amplitude'); ax.plot([], [], color=V3, lw=2, label='v3 amplitude')
ax.axhline(1.0, color='#999999', ls='--', lw=1.2, zorder=0)
ax.set_xticks(range(3), [LAB[t] for t in T]); ax.set_xlim(-0.6, 2.6); ax.set_ylim(0.4, 1.15)
ax.set_ylabel('amplitude (CDL units)'); ax.yaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
ax.set_title('The floor holds in every subset', loc='left', fontsize=12.5, color=INK)
ax.text(-0.075, 1.07, 'F', transform=ax.transAxes, fontsize=15, fontweight='bold', color=INK)
ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=3, frameon=False, fontsize=9.5, handletextpad=0.4, columnspacing=1.4)
fig.savefig('Figure5_EF.png', dpi=250)
top = Image.open('/home/claude/ms/figures/Figure4_deimprint.png').convert('RGB'); bot = Image.open('Figure5_EF.png').convert('RGB')
if bot.width != top.width: bot = bot.resize((top.width, round(bot.height * top.width / bot.width)), Image.LANCZOS)
out = Image.new('RGB', (top.width, top.height + bot.height), 'white'); out.paste(top, (0, 0)); out.paste(bot, (0, top.height))
out.save('Figure5_deimprint_referee.png'); print(top.size, bot.size, out.size)
