# Distributed under the Boost Software License, Version 1.0.
"""Compare matched resolution changes and the numerical estimate at the joint setting."""
import csv
from pathlib import Path
from matplotlib import pyplot as plt
from matplotlib.ticker import FormatStrFormatter
from plot_style import apply_style, turbo_colors

apply_style()
plt.rcParams.update({'svg.hashsalt':'s5', 'axes.spines.right':False, 'axes.spines.top':False})
report = Path('report')
with (report/'s5-table.csv').open() as f:
    data = {(r['case'],r['run'].split('/')[0]):r for r in csv.DictReader(f)}
with (report/'s5-decisions.csv').open() as f:
    scores = {r['observable']:r for r in csv.DictReader(f)}
fig, grid = plt.subplots(3,2,figsize=(11.6,11.8))
fig.subplots_adjust(left=.085,right=.97,top=.89,bottom=.075,hspace=.57,wspace=.25)
fig.text(.032,.965,'Soft ball with vent release',fontsize=20,weight='bold')
fig.text(.032,.938,'Shading shows the comparison band. Error bars add the four resolution changes at the joint setting.',fontsize=11)
blue, green, orange, red = turbo_colors(4)
ink = plt.rcParams['text.color']
paths = [('N4, 4 R, 25 μs',['coarse','base','pitch','finer'],blue,'o'),
         ('N6, 12 R, 25 μs',['t40','t33'],orange,'s'),
         ('N6, 12 R, 12.5 μs',['h50','h40','joint'],red,'^')]


def curve(ax, shot, group, k, label, colour, marker, x='h_R'):
    rows = [data[shot,n] for n in group]
    values = [float(r[k]) if r.get(k) and r['status']=='done' and r['ledger_pass']=='True'
              else float('nan') for r in rows]
    scale = [1/float(r[x]) if x=='h_R' else float(r[x]) for r in rows]
    ax.plot(scale,values,color=colour,label=label,marker=marker,lw=1.65,ms=5)
    for xi,yi,r in zip(scale,values,rows):
        if r['eligible']!='True':
            ax.plot(xi,yi,'x',color=ink,ms=9,mew=1.6,zorder=4)
    if group[-1]=='joint' and k in scores and scores[k].get('error'):
        ax.errorbar(scale[-1],values[-1],yerr=float(scores[k]['error']),color=colour,
                    fmt='none',lw=1.3,capsize=4)


def band(ax, k):
    score = scores[k]
    ax.axhspan(float(score['low']),float(score['high']),color=green,alpha=.16,lw=0)
    ax.axhline((float(score['low'])+float(score['high']))/2,ls=':',color=ink,lw=.9)


for ax in grid.flat:
    ax.grid(axis='y',color='#8c99a7',alpha=.21,lw=.7)
    ax.set_xticks([16,20,25,30])
    ax.set_xlim(15,31)
    ax.set_xlabel(r'Inverse pitch $R/h$')
    ax.tick_params(length=0,pad=5)
for ax,k,shot,title in zip(grid.flat,('et','en','contact_ms'),'AAB',
                          ('A   Horizontal ratio','A   Upward ratio','B   Loaded span (ms)')):
    ax.set_title(title,loc='left',pad=10,weight='bold')
    band(ax,k)
    for label,path,colour,marker in paths:
        curve(ax,shot,path,k,label,colour,marker)
    if shot=='A':
        ax.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
ax = grid[1,1]
ax.set_title('B   Other clocks (ms)',loc='left',pad=10,weight='bold')
band(ax,'t99_ms')
for label,k,colour,marker in [('Plane to plane','plane_span_ms',blue,'o'),
                              ('First load to return','load_to_plane_ms',orange,'s'),
                              ('99% impulse','t99_ms',red,'^')]:
    curve(ax,'B',paths[-1][1],k,label,colour,marker)
ax.set_xlim(19,31)
ax.set_xticks([20,25,30])
ax.legend(loc='best',fontsize=8)
for ax,k,title in zip(grid[2],['front_brake_Ns','rest_brake_Ns'],['0 to 45°','45 to 180°']):
    ax.set_title(f'A   Brake impulse, {title} (N s)',loc='left',pad=10,weight='bold')
    for label,path,colour,marker in paths:
        curve(ax,'A',path,k,label,colour,marker)
    ax.yaxis.set_major_formatter(FormatStrFormatter('%.4f'))
fig.legend(*grid[0,0].get_legend_handles_labels(),loc='upper left',bbox_to_anchor=(.026,.93),ncol=3,fontsize=10)
fig.text(.032,.030,'Crosses mark ineligible histories. Their points and error bars are diagnostic only. All timing comparisons are conditional.',fontsize=10)
fig.text(.032,.012,'Angles use the wall normal from forward horizontal. Other clocks use N6 at 12 R and 12.5 μs.',fontsize=10)
fig.savefig(report/'s5-convergence.svg',metadata={'Date':None,'Title':'S5 vent refinement and sector impulse'})
fig.savefig('review.png',dpi=92)
