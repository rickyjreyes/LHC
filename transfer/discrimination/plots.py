from analysis import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
mpl.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'lhcb','axes.spines.top':False,
                     'axes.spines.right':False,'axes.titleweight':'bold','font.size':10})
a=json.load(open('diagnostics.json'))
colors=['#136c76','#c0562d','#4e4a99','#202e49','#8a6832']
def save(fig,name):
    fig.tight_layout()
    fig.savefig(name+'.svg',metadata={'Date':None})
    plt.close(fig)

fig,axes=plt.subplots(1,3,figsize=(11,4.1),subplot_kw=dict(projection='polar'))
for ax,(d,v) in zip(axes,a['full'].items()):
    for i,name in enumerate(names[:5]):
        r=v['rows'][name]
        p=r['psi']
        ax.plot([p,p],[0,r['A']],color=colors[i],marker='o',ms=4,label=name.replace('_',' '))
        ax.plot(np.linspace(*(p+np.array(r['phase95_offsets']))),np.full(50,r['A']),color=colors[i])
    ax.plot([.1889538223]*2,[0,.42],'--',color='gray',label='CMS reference')
    ax.set_ylim(0,.42)
    ax.set_title('Degree '+d,pad=15)
    ax.tick_params(labelsize=8)
axes[1].legend(loc='upper center',bbox_to_anchor=(.5,-.15),ncol=3,frameon=False)
save(fig,'phase')
fig,axes=plt.subplots(1,2,figsize=(10,3.8))
for i,(d,v) in enumerate(a['full'].items()):
    r=v['rows']['window_vs_pool']
    lo,hi=np.array(r['loss_range'])*100
    axes[0].plot([lo,hi],[i]*2,'o-',lw=5,color=colors[i])
    p=np.array(json.load(open('profiles.json'))[d])
    axes[1].plot(np.degrees(p[:,0]),p[:,2],color=colors[i],label='Degree '+d)
axes[0].set(yticks=range(3),yticklabels=['Degree 4','Degree 6','Degree 8'],
            xlim=(0,100),xlabel='Information projected out (%)',title='Loss across harmonic directions')
axes[0].grid(axis='x',alpha=.3)
axes[1].set(xlabel='Assumed signal phase (degrees)',ylabel='Twice log likelihood loss',
            title='Joint profile at assumed 50% purity')
axes[1].legend(frameon=False)
save(fig,'sensitivity')
