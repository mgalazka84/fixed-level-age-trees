"""Generate Figure 2 from results/depth_two.csv produced by finite_sizes.py."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FixedLocator, NullLocator

base = Path(__file__).resolve().parents[1]
z = np.genfromtxt(base / 'results' / 'depth_two.csv', names=True, delimiter=',')
plt.rcParams.update({'font.size': 8.5, 'font.family': 'DejaVu Serif',
                     'mathtext.fontset': 'dejavuserif', 'pdf.fonttype': 42,
                     'axes.linewidth': 0.6, 'xtick.direction': 'out',
                     'ytick.direction': 'out', 'lines.solid_capstyle': 'round'})
fig, ax = plt.subplots(figsize=(5.42, 1.98))
fig.subplots_adjust(left=.101, right=.972, top=.942, bottom=.229)
ax.set_xscale("log")
ax.set_xlim(95, 5.55e7)
ax.set_ylim(.11,.815)
ax.set_yticks([.2,.4,.6,.8])
ax.xaxis.set_major_locator(FixedLocator([10**x for x in range(2,8)]))
ax.xaxis.set_minor_locator(NullLocator())
ax.grid(axis='y', color='#d5d9dc', linewidth=.48)
ax.spines[['top','right']].set_visible(False)
ax.tick_params(length=2.4,width=.6,pad=3.0)
ax.set_xlabel('Number of leaves ' + r'$n$', labelpad=1.5)
ax.set_ylabel('Probability', labelpad=3.0)
ax.plot(z['n'], z['corrected'], color='#007563', lw=1.45, ls=(0,(4.,2.2)),label=r'$(A_n+3/2)/\mathcal{H}_n$')
ax.plot(z['n'], z['v2'],color='#162b43',lw=1.55,label=r'$v_2(n)$ from the recursion')
ax.plot(z['n'], z['b2'], color='#a24a10',lw=1.7,ls=(0,(1.2,1.8)),label=r'$b_2(n)$')
ax.legend(frameon=False, loc='upper right', borderaxespad=.12,
          handlelength=2.65, fontsize=8.0, labelspacing=.24)
fig.savefig(base / 'figures' / 'depth_two.pdf', metadata={'Title':'A leaf within two edges of the root','CreationDate':None,'ModDate':None})
