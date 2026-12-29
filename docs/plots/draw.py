# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import docs, hs, plt, np, curve, save


def read(key):
    return np.loadtxt(docs / 'data' / (key+'.csv'), delimiter=',', skiprows=2).T


def canvas(height=2.45, panels=1):
    return plt.subplots(1, panels, figsize=(hs.WIDTH, height), layout='constrained')


def key(ax, n=3):
    ax.legend(loc='lower center', bbox_to_anchor=(.5, 1.01), ncol=n)


def trace(ax, x, y, name, i=0):
    ax.plot(x, y, color=hs.SERIES[i], ls=hs.DASHES[i], lw=1.6, label=name)


def samples(ax, x, y):
    ax.plot(x, y, 'o', ms=3.4, color=hs.SLATE, mfc='white', label='Readings', zorder=4)


def gauge():
    t, y = read('gauge')
    x, truth, ordinary, robust = read('fits')
    fig, (a,b) = canvas(2.75, 2)
    samples(a, t, y)
    trace(a, x, truth, 'Known wave', 2)
    a.set(xlabel='Time (s)', ylabel='Height (m)', xlim=(-.1,4.1), ylim=(-1.15,1.75))
    key(a, 2)
    trace(b, x, robust, 'Huber')
    trace(b, x, ordinary, 'Least squares', 1)
    b.axvline(2, color=hs.TEAL, lw=1.15, ls=':')
    b.set(xlim=(1.56,2.34), ylim=(.82,1.095), xlabel='Time near the crest (s)',
          xticks=[1.6,1.8,2,2.2])
    key(b, 2)
    save(fig, 'gauge', 'One false reading before a known crest at two seconds pulls the least-squares peak to the left. The Huber fit stays close to two seconds.')


def basis():
    x, *weights = read('basis')
    fig, ax = canvas(2.15)
    for j, y in enumerate(weights):
        trace(ax, x, y, '$B_{%d}$' % (j+4), j)
    ax.set(xlabel='Time (s)', ylabel='Basis value', xticks=np.arange(0, 4.1, .5))
    key(ax, 4)
    save(fig,'basis','Four consecutive cubic B-splines on uniform half-second intervals. Only local measurements enter a row of the fit.')


def smoothing():
    j, lam, scores, edf = read('smooth')
    fig, (a,b) = canvas(2.7, 2)
    for i, count in enumerate((4,5,12)):
        ix = j == count
        curve(a,i,lam[ix],scores[ix],str(count))
        curve(b,i,lam[ix],edf[ix],str(count))
    for ax in (a,b):
        ax.set(xscale='log', xlabel='Penalty  $λ$', xticks=10.**np.arange(-6,3,2))
        key(ax)
    a.set(yscale='log',ylabel='GCV (m²)')
    b.set(ylabel='Effective degrees of freedom')
    save(fig,'smoothing','A grid search with four, five and twelve spans shown. Heavy penalties lose the shape of the gauge signal and suppress effective degrees of freedom.')


def rating():
    x, free, constrained = read('discharge')
    u, y = read('rating')
    fig, ax = canvas()
    trace(ax,x,constrained,'Monotone, pinned')
    trace(ax,x,free,'Free',1)
    samples(ax,u[u<=1.25],y[u<=1.25])
    ax.set(xlim=(-.05,1.3),ylim=(-1,5),xlabel='Stage (m)',ylabel='Discharge (m³/s)')
    key(ax)
    save(fig,'rating','Low-stage part of a synthetic rating curve. The constrained fit goes through the origin and cannot turn down between measurements.')


def cells():
    left, right, depth = read('cells')
    x,y = read('profile')
    fig,ax=canvas()
    trace(ax,x,y,'Spline')
    ax.stairs(depth,np.r_[left,right[-1]],baseline=None,color=hs.WINE,ls='--',lw=1.4,label='Cell means')
    ax.set(xlabel='Position (m)',ylabel='Depth (m)')
    key(ax,2)
    save(fig,'cells','A depth profile has the same integral as the height of each step times its width.')


def geometry():
    _,x,y = read('curve')
    u,v,z = read('bed')
    f,(a,b) = canvas(2.8,2)
    trace(a,x,y,'Profile')
    a.vlines(.75,.5,1.5,colors=hs.WINE,linestyles='--')
    a.scatter([.75,.75],[.5,1.5],s=22,color=hs.WINE,zorder=4)
    a.set(xlabel='Horizontal position (m)',ylabel='Height (m)',xticks=[0,.25,.5,.75,1],
          title='(a)  Folded profile')
    a.set_aspect(.72)
    # These are fitted bed elevations expressed as positive depths in metres.
    U,V = np.unique(u),np.unique(v)
    im=b.contourf(U,V,z.reshape(len(U),len(V)).T,levels=np.arange(2,6.01,.25),cmap='cavity')
    b.contour(U,V,z.reshape(len(U),len(V)).T,levels=[3,4,5],colors=[hs.PAPER],linewidths=.8)
    b.set(xlabel='East (m)',ylabel='North (m)',title='(b)  Fitted depth',aspect='equal')
    f.colorbar(im,ax=b,label='Depth (m)',ticks=[2,3,4,5,6],shrink=.84)
    save(f,'geometry','A vertical line meets the parametric arc twice. In the bed map each horizontal position has one depth.')


def shore():
    i, depth, fitted = read('shore')
    lam, rss, slope, se = read('slopes')
    chosen = np.argmin(abs(rss - len(i)*.05**2))
    fig, (a, b) = canvas(2.7, 2)
    change = 100*(fitted-depth)
    a.bar(i, change, color=np.where(change > 0, hs.NAVY, hs.WINE), width=.6)
    a.axhline(0, color=hs.SLATE, lw=.7)
    a.set(xlabel='Cell from shore', ylabel='Change in mean (cm)', xticks=i)
    a.set_title('(a)  Fitted minus observed', loc='left')
    x = np.arange(len(lam))
    b.axhline(.4, color=hs.TEAL, ls='--', lw=1.4)
    for j in x:
        b.errorbar(j, slope[j], yerr=se[j], fmt='o', capsize=3,
                   color=hs.NAVY, mfc=hs.NAVY if j == chosen else 'white', ms=5)
    b.set(xlabel='Penalty  λ (m³)', ylabel='Slope at 2 m', xticks=x,
          xticklabels=[f'{v:g}' for v in lam], xlim=(-.5, len(lam)-.5))
    b.set_title('(b)  Slope ± one standard error', loc='left')
    save(fig, 'shore', 'Depth adjustments in eight equal cells cancel in the total. The selected fit gives a slope near the known value 0.4 with a smaller standard error than the unpenalised fit.')


def raster():
    fig, axes = canvas(2.6, 2)
    for ax, name, title in zip(axes, ('source', 'mapped'),
                                ('(a)  Survey cells', '(b)  Transferred means')):
        left, right, bottom, top, mean = read(name)
        x, y = np.unique(np.r_[left, right]), np.unique(np.r_[bottom, top])
        z = mean.reshape(len(y)-1, len(x)-1)
        assert np.all((z >= 2) & (z <= 4))
        im = ax.pcolormesh(x, y, z, cmap='cavity', vmin=2, vmax=4,
                           edgecolors=hs.PAPER, linewidth=.35)
        ax.set(xlabel='East (m)', xticks=range(5), yticks=range(4), aspect='equal')
        ax.set_title(title, loc='left')
    axes[0].set_ylabel('North (m)')
    bar = fig.colorbar(im, ax=axes, label='Mean depth (m)', ticks=[2, 2.5, 3, 3.5, 4],
                       shrink=.77, pad=.04)
    bar.solids.set_rasterized(False)
    bar.solids.set_edgecolor('face')
    save(fig, 'raster', 'The same shallow western shoal and deep eastern channel on two grids. Both sets of mean depths give a total volume of 36 cubic metres.')


def river():
    h,q = read('noxubee')
    stages,root = read('river')
    knots,values = read('breaks')
    fig,(a,b) = canvas(2.95,2)
    samples(a,h,np.sqrt(q))
    trace(a,stages,root,'Quadratic spline')
    a.set(xlabel='Stage (m)',ylabel='Square root of discharge  (m³/s)½')
    key(a,2)
    samples(b,h,q)
    trace(b,stages,root**2,'Discharge')
    b.plot(knots,values,'s',ms=4.4,mfc='none',mec=hs.WINE,label='Knots',zorder=5)
    b.set(yscale='log',xlabel='Stage (m)',ylabel='Discharge (m³/s)')
    key(b,2)
    save(fig,'river','Noxubee River, 1970 to 1979. The square root of discharge is fitted against stage. Squaring the curve gives discharge, shown on a logarithmic scale.')


def tut_gauge():
    t, _, _, spiked, _ = read('tut_gauge_samples')
    x, exact, ols, huber = read('tut_gauge_fits')
    ts, se_cond, se_hc2, se_true = read('tut_gauge_se')
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.05), layout='constrained')
    a.plot(t, spiked, 'o', ms=2.8, color=hs.SLATE, mfc='white', mew=0.8,
           label='Readings', zorder=3)
    a.plot(t[42], spiked[42], 'D', ms=4.8, color=hs.OCHRE, mfc='white', mew=1.2,
           label='Spike', zorder=5)
    a.plot(x, exact, color=hs.TEAL, ls=':', lw=1.35, label='Exact wave', zorder=2)
    a.plot(x, ols, color=hs.WINE, ls=hs.DASHES[1], lw=1.55, label='OLS', zorder=4)
    a.plot(x, huber, color=hs.NAVY, ls='-', lw=1.65, label='Huber', zorder=5)
    a.set(xlabel='Time (s)', ylabel='Elevation (m)',
          xlim=(-0.15, 6.15), ylim=(-1.22, 2.02), xticks=[0, 1.5, 3, 4.5, 6])
    a.set_title('(a)  Spiked gauge record', loc='left', pad=38)
    a.legend(loc='lower center', bbox_to_anchor=(0.5, 1.01), ncol=3, handlelength=1.5)
    b.plot(ts, 100 * se_true, color=hs.TEAL, ls=':', lw=1.45, label='True SE')
    b.plot(ts, 100 * se_cond, color=hs.WINE, ls=hs.DASHES[1], lw=1.55, label='Conditional')
    b.plot(ts, 100 * se_hc2, color=hs.NAVY, ls='-', lw=1.65, label='HC2')
    b.set(xlabel='Time (s)', ylabel='Standard error (cm)',
          xlim=(-0.15, 6.15), ylim=(0.0, 3.5), xticks=[0, 1.5, 3, 4.5, 6])
    b.set_title('(b)  Heteroskedastic uncertainty', loc='left', pad=38)
    b.legend(loc='lower center', bbox_to_anchor=(0.5, 1.01), ncol=3, handlelength=1.5)
    save(fig, 'tut_gauge',
         'Left: synthetic wave-gauge readings with a single electrical spike before the crest; ordinary least squares shifts left while precision-weighted Huber stays on the true wave. Right: pointwise standard error across the cycle; the conditional band stays nearly flat whereas HC2 tracks the true crest-peaked heteroskedastic uncertainty.')


def tut_rating():
    h_obs, _, flood_q, is_anom = read('tut_rating_obs')
    h, _, free_q, mono_q, _, mono_rt, env_lo, env_hi = read('tut_rating_curves')
    good = is_anom == 0
    bad = is_anom == 1
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.05), layout='constrained')
    a.axhline(53.0, color=hs.SLATE, ls=':', lw=1.0, zorder=1)
    a.plot(h_obs[good], flood_q[good], 'o', ms=3.1, color=hs.SLATE, mfc='white',
           mew=0.85, label='Gaugings', zorder=3)
    a.plot(h_obs[bad], flood_q[bad], 's', ms=4.8, color=hs.OCHRE, mfc='white',
           mew=1.25, label='Anomaly', zorder=5)
    a.plot(h, free_q, color=hs.WINE, ls=hs.DASHES[1], lw=1.55, label='Free', zorder=4)
    a.plot(h, mono_q, color=hs.NAVY, ls='-', lw=1.65, label='Monotone', zorder=5)
    a.set(xlabel='Stage h (m)', ylabel='Discharge Q (m³/s)',
          xlim=(0.4, 4.65), ylim=(-4.0, 108.0), xticks=[0.5, 1.5, 2.5, 3.5, 4.5])
    a.set_title('(a)  Non-monotone dip vs recovery', loc='left', pad=38)
    a.legend(loc='lower center', bbox_to_anchor=(0.5, 1.01), ncol=2, handlelength=1.5)
    b.fill_between(h, env_lo, env_hi, color=hs.SAND, alpha=0.95, zorder=1, label='10–90% band')
    b.plot(h, env_lo, color=hs.TEAL, ls=hs.DASHES[1], lw=1.15, zorder=2)
    b.plot(h, env_hi, color=hs.TEAL, ls=hs.DASHES[1], lw=1.15, zorder=2)
    b.plot(h_obs[good], np.sqrt(flood_q[good]), 'o', ms=3.1, color=hs.SLATE,
           mfc='white', mew=0.85, zorder=3)
    b.plot(h_obs[bad], np.sqrt(flood_q[bad]), 's', ms=4.8, color=hs.OCHRE,
           mfc='white', mew=1.25, zorder=5)
    b.plot(h, mono_rt, color=hs.NAVY, ls='-', lw=1.65, label='Huber fit', zorder=4)
    b.set(xlabel='Stage h (m)', ylabel='√Q (m³/s)½',
          xlim=(0.4, 4.65), ylim=(-0.3, 10.6), xticks=[0.5, 1.5, 2.5, 3.5, 4.5])
    b.set_title('(b)  Monotone fit and envelopes', loc='left', pad=38)
    b.legend(loc='lower center', bbox_to_anchor=(0.5, 1.01), ncol=2, handlelength=1.5)
    save(fig, 'tut_rating',
         'Left: stage-discharge curve with one flood anomaly; the unconstrained spline dips near four metres and crosses 53 cubic metres per second three times, whereas the monotone Huber fit rises cleanly from the bed datum at 0.5 metres. Right: the same gaugings in square-root discharge coordinates with monotone 10 and 90 percent quantile envelopes.')


def tut_bathymetry():
    left, right, bottom, top, mean = read('tut_bathy_fine')
    x_f = np.unique(np.r_[left, right])
    y_f = np.unique(np.r_[bottom, top])
    z_f = mean.reshape(len(y_f) - 1, len(x_f) - 1)
    xp, exact_p, diff_p, rough_p = read('tut_bathy_plane')
    cl, cr, cm = read('tut_bathy_cells')
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.55), layout='constrained',
                               gridspec_kw={'width_ratios': [1.26, 1.0]})
    fig.get_layout_engine().set(w_pad=0.12, wspace=0.06)
    im = a.pcolormesh(x_f, y_f, z_f, cmap='cavity', vmin=2.8, vmax=4.6,
                      edgecolors=hs.PAPER, linewidth=0.25)
    a.set(xlabel='East x (m)', ylabel='North y (m)',
          xticks=[0, 4, 8, 12], yticks=[0, 2, 4, 6, 8], aspect='equal')
    a.set_title('(a)  Transferred shoal means', loc='left', pad=8)
    cbar = fig.colorbar(im, ax=a, label='Mean depth (m)',
                        ticks=[3.0, 3.5, 4.0, 4.5], fraction=0.058, pad=0.04)
    cbar.solids.set_rasterized(False)
    cbar.solids.set_edgecolor('face')
    b.stairs(cm, np.r_[cl, cr[-1]], baseline=None, color=hs.SLATE, ls=':',
             lw=1.1, label='Cell means', zorder=2)
    b.plot(xp, diff_p, color=hs.WINE, ls=hs.DASHES[1], lw=1.6,
           label='Difference', zorder=4)
    b.plot(xp, rough_p, color=hs.NAVY, ls='-', lw=1.65,
           label='Roughness', zorder=5)
    b.plot(xp, exact_p, color=hs.TEAL, ls=':', lw=1.35,
           label='Exact plane', zorder=6)
    b.set(xlabel='East x (m)', ylabel='Depth at y = 3 m (m)',
          xlim=(-0.2, 10.2), ylim=(2.05, 4.15), xticks=[0, 2, 4, 6, 8, 10])
    b.set_title('(b)  Uneven-knot penalty trap', loc='left', pad=8)
    b.legend(loc='upper left', ncol=1, handlelength=1.6, borderaxespad=0.35)
    save(fig, 'tut_bathymetry',
         'Left: conservative transfer of a noisy 8 by 6 coastal shoal survey onto a fine 24 by 16 wave-model mesh using roughness smoothing. Right: cross-shore slice of a tilted plane on unequal cells smoothed with lambda equals 5; coefficient differences bend the plane, whereas the second-derivative roughness penalty preserves it to machine precision.')


if __name__ == '__main__':
    for draw in (gauge,basis,smoothing,rating,cells,shore,geometry,raster,river,
                 tut_gauge,tut_rating,tut_bathymetry):
        draw()
