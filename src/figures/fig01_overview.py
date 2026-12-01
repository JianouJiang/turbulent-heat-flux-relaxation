"""Three separate scalar calculations on one channel flow and a measured flux response.

The channel sketches have the dimensions of R1. The prescribed scalar varies
throughout the channel and is uniform in z. All three channels centre the periodic span on the same
instantaneous R1 streamwise velocity fluctuation at z=0. The cutaways expose the velocity plane while the scalar
shading shows the full extent of each input.
The lower panels read complex amplitudes averaged over the six realizations.
"""
import json
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.path import Path as PlotPath
from matplotlib.patches import ConnectionPatch, Polygon
from pathlib import Path
import sys
sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]
import channel_moments as C
import figure_style as S
import matplotlib.pyplot as plt

SKETCH_RUN = 'realization_1/result.json'


def wave(a, x):
    return np.real(a * np.exp(2j * np.pi * x))


def signed_map(positive, strength=1.):
    endpoints = np.array([to_rgb('#a8a8a8'), to_rgb('white'), to_rgb(positive)])
    return LinearSegmentedColormap.from_list('signed forcing', 1. - strength * (1. - endpoints))


def channel(ax, kind, lx, lz, kh, sl, velocity_map):
    """Show the R1 plane at z=0, halfway across a spanwise-periodic channel."""
    near = lz / 2
    far = -near

    def view(x, y, z):
        return x + .31 * (near-z), y + .22 * (near-z)

    color = S.FAMILIES['m1' if kind == 'mean' else kind][1]
    xs = np.linspace(0, lx, 257 if kind == 'mean' else 769)
    ys = np.linspace(-1, 1, 97) if kind == 'mean' else np.array([-1., 1.])

    def filled_plane(x, y, values, **kwargs):
        mesh = ax.pcolormesh(x, y, values, shading='gouraud', linewidth=0,
                             rasterized=False, **kwargs)
        points = mesh.get_coordinates()
        outline = PlotPath(points[[0,0,-1,-1,0], [0,-1,-1,0,0]], closed=True)
        mesh.set_clip_path(outline, ax.transData)
        return mesh

    def surface(x, y, z, opacity, order, name):
        field = np.cos(kh*x)
        if kind == 'mean':
            field = field * np.sin(8*np.pi*(y+1)/2)
        xx, yy = np.broadcast_arrays(*view(x,y,z))
        values = np.broadcast_to(field, xx.shape)
        # Preblend the scalar tint with paper. Some PDF viewers ignore alpha on a Gouraud mesh.
        mesh = filled_plane(xx, yy, values, cmap=signed_map(color, opacity),
                            vmin=-1, vmax=1, alpha=1., zorder=order)
        mesh.set_gid(kind + '-' + name)

    # Keep the full extent of each scalar face. Expose the midspan as a cutaway drawn above them.
    for label, z0, z1, order in (('far', far, 0., 1.), ('near', 0., near, 3.)):
        behind = label == 'far'
        x, z = np.meshgrid(xs, [z0, z1])
        if kind == 'wall':
            surface(x, -1., z, .72, order, 'lower-' + label)
            continue
        if kind == 'mean':
            # The upper wall itself is isothermal. The horizontal section
            # shows the last temperature antinode immediately below it.
            surface(x, 1.-1./8, z, .58 if behind else .33, order, 'upper-' + label)
            face_opacity = .44 if behind else .50
        else:
            surface(x, -1., z, .34 if behind else .24, order, 'lower-' + label)
            surface(x, 1., z, .55 if behind else .31, order+.02, 'upper-' + label)
            face_opacity = .38 if behind else .47
        y, z = np.meshgrid(ys, [z0, z1], indexing='ij')
        surface(lx, y, z, .44 if behind else .35, order+.04, 'end-' + label)
        x, y = np.meshgrid(xs, ys)
        surface(x, y, z0 if behind else z1, face_opacity, order+(-.02 if behind else .06), label)

    # The archive samples z=0. Periodicity lets us put the origin in the
    # middle without translating the data. Close the periodic x seam at Lx.
    ux, uy = view(np.r_[sl['x'], lx], sl['y'], 0.)
    u_prime = np.column_stack((sl['u_prime'].T, sl['u_prime'][0]))
    x_border = np.array([0., lx, lx, 0., 0.])
    y_border = np.array([-1., -1., 1., 1., -1.])
    midspan = view(x_border, y_border, 0.)
    ax.add_patch(Polygon(np.column_stack(midspan), closed=True, facecolor='white',
                         edgecolor='none', zorder=5.5, gid='r1-midspan-backing'))
    filled_plane(ux, uy, u_prime, cmap=velocity_map.cmap, norm=velocity_map.norm,
                 alpha=1., zorder=6.).set_gid('r1-velocity')
    ax.plot(*midspan, color=S.INK2, lw=.42, zorder=6.1, gid='r1-midspan-outline')

    # The slice is inside the box. Only the near rim and the near halves of its
    # spanwise edges cross in front of it. The scalar faces stay behind the cutaway.
    front_ink = '#4b4f52'
    for z, rim, ink, width, order in ((far, 'far', S.MUTED, .55, .8),
                                       (near, 'near', front_ink, .65, 7.)):
        ax.plot(*view(x_border,y_border,z), color=ink, lw=width, zorder=order,
                gid='channel-rim-' + rim)
    for x, end in ((0., 'inlet'), (lx, 'outlet')):
        for y, wall in ((-1., 'lower'), (1., 'upper')):
            for z0, z1, half, ink, width, order in (
                    (far, 0., 'far', S.MUTED, .55, 3.9),
                    (0., near, 'near', front_ink, .65, 6.9)):
                ax.plot(*zip(view(x,y,z0), view(x,y,z1)), color=ink, lw=width, zorder=order,
                        gid=f'channel-depth-{end}-{wall}-{half}')
    ax.set(xlim=(-.25,lx+.31*lz+.2), ylim=(-1.2,1+.22*lz+.2), aspect='equal')
    ax.set_axis_off()
    return view


def channel_axes(ax, view, near):
    origin = view(0, -1, near)
    for label, tip, offset, ha, va in (
        ('$x$, flow', view(2.55,-1,near), (1,-2.5), 'left', 'top'),
        ('$y$', view(0,1.05,near), (-2.5,0), 'right', 'center'),
        ('$z$', view(0,-1,near+3.5), (-1.5,-.5), 'right', 'center'),
    ):
        arrow = dict(arrowstyle='-|>', mutation_scale=6, lw=.7, color=S.INK,
                     shrinkA=0, shrinkB=0)
        ax.annotate('', xy=tip, xytext=origin, arrowprops=arrow,
                    annotation_clip=False, zorder=8)
        ax.annotate(label, xy=tip, xytext=offset, textcoords='offset points',
                    ha=ha, va=va, annotation_clip=False, zorder=8)


def connect(fig, start, end, ta, tb, color, name):
    leader = ConnectionPatch(start, end, ta, tb, arrowstyle='->', mutation_scale=7,
                             linewidth=.7, color=color, shrinkA=1, shrinkB=2)
    leader.set_gid(name)
    fig.add_artist(leader)


def main():
    sl = S.load_npz('fig01_slice.npz')
    wf = S.load_npz('fig01_waveforms.npz')
    kh = float(wf['kh'])
    r0 = float(np.real(wf['r0_mean']))
    q, D, drv, P = (complex(wf[f'{key}_mean']) for key in ('q','D','drive','P'))
    scale = abs(drv/r0)
    grid = json.loads((C.DATA/SKETCH_RUN).read_text())['grid']
    lx, lz = grid['lx'], grid['lz']
    fig = plt.figure(figsize=(S.PAGE, 4.12))
    fig.text(.012,.965,'(a)',ha='left')
    fig.text(.055,.965,'Separate scalar cases on one velocity field',ha='left')
    velocity_map = plt.cm.ScalarMappable(norm=Normalize(-4, 4), cmap='RdBu_r')
    fig.text(.655,.965,r"Shared R1 slice, $u'^{+}$", ha='left')
    cax = fig.add_axes([.835,.970,.117,.014], label='velocity-scale')
    bar = fig.colorbar(velocity_map, cax=cax, orientation='horizontal',
                       ticks=[-4,0,4], extend='both')
    bar.ax.tick_params(length=2, pad=3)
    bar.outline.set_linewidth(.45)
    bar.solids.set_rasterized(False)
    cols = {'mean':.054, 'wall':.367, 'source':.683}
    heads = {'mean':r'Prescribed mean temperature, $m=8$','wall':'Lower-wall temperature','source':'Volumetric source'}
    colors = {k:S.FAMILIES['m1' if k=='mean' else k][1] for k in cols}
    boxes = {}
    for name, left in cols.items():
        fig.text(left,.899,heads[name],color=colors[name])
        ax = fig.add_axes([left,.746,.278,.145], label=f'{name}-channel')
        view = channel(ax,name,lx,lz,kh,sl,velocity_map)
        boxes[name] = (ax,view)
        if name=='mean':
            channel_axes(ax, view, lz/2)

    x = np.linspace(0,lx,1100)
    for name, left in list(cols.items())[1:]:
        ax = fig.add_axes([left,.518,.263,.198], label=f'{name}-waveforms')
        col = colors[name]
        kvals = [kh, 0., .5, 6.]
        for index, kval in enumerate(kvals):
            yoff=3-index
            ax.axhline(yoff,color='#d5d5d2',lw=.45,zorder=0)
            amplitude = .32*np.cos(kval*x)
            ax.plot(x,yoff+amplitude,color=col,lw=.86,ls='--' if kval==0 else '-')
        ax.set(xlim=(0,lx),ylim=(-.4,3.46),xticks=[],yticks=range(4),
               yticklabels=[f'{v:g}' for v in kvals[::-1]])
        ax.set_ylabel('$kh$',labelpad=0)
        ax.tick_params(axis='both',which='both',length=0,pad=2)
        for sp in ax.spines.values(): sp.set_visible(False)
        ax.set_xlabel('$x/h$ along the flow',labelpad=2)
        box, view = boxes[name]
        # The end of each leader meets the kh=2 waveform at the same x as the field it samples.
        sample = .875*lx
        connect(fig,view(sample,-1,lz/2),(sample,3+.32*np.cos(kh*sample)),box.transData,
                ax.transData,col,name+'-to-waveform')
    # The four tiles are samples of a fixed mean spanning the entire channel.
    yy = np.linspace(-1,1,90)
    xx = np.linspace(0,2*np.pi/kh,100)
    chosen = None
    for row,m in enumerate((8,1)):
        for j,k in enumerate((0.,kh)):
            ax=fig.add_axes([.123+.083*j,.590-.067*row,.068,.051], label=f'profile-{m}-{k:g}')
            field = np.sin(m*np.pi*(yy[:,None]+1)/2)*np.cos(k*xx)
            ax.pcolormesh(xx,yy,field,cmap=signed_map(colors['mean']),vmin=-1,vmax=1,shading='gouraud',rasterized=False)
            ax.set(xticks=[],yticks=[])
            if row==1:
                ax.set_xlabel('$x$',labelpad=2)
            if j==1:
                ax.yaxis.set_label_position('right')
                ax.set_ylabel('$y$',rotation=0,ha='left',va='center',labelpad=3)
            if row==0: ax.set_title(f'$kh={k:g}$',pad=4)
            if j==0: ax.set_ylabel(f'$m={m}$',rotation=0,va='center',ha='right',labelpad=3)
            if (m,k)==(8,kh):
                box, view = boxes['mean']
                connect(fig,view(.98*lx,-.875,lz/2),(.92,1),box.transData,ax.transAxes,
                        colors['mean'],'mean-to-mode')
            if (m,k)==(1,kh):
                chosen=ax
                for edge in ax.spines.values():
                    edge.set_color(colors['mean'])
                    edge.set_linewidth(1.05)
    bx=fig.add_axes([.084,.108,.440,.268])
    cx=fig.add_axes([.578,.108,.408,.268],sharex=bx)
    fig.text(.087,.393,r'(b)  Waveforms at $m=1$, $kh=2$, six realizations')
    fig.text(.58,.393,'(c)  Same crests and amplitudes')
    # The selected input leads to its matching parameters in the (b) heading.
    # Leave the x label centred beneath the selected tile.
    shaft = .86
    tile_x = chosen.get_position().x0 + shaft * chosen.get_position().width
    connect(fig,(shaft,0),(tile_x,.416),chosen.transAxes,fig.transFigure,
            colors['mean'],'mode-to-response')
    fig.text(tile_x-.012,.459,'Flux response to this mode',color=colors['mean'],
             ha='right',va='center')
    xl=np.linspace(0,1,500)
    drive='#203b80'
    series=((drv/r0,'drive$/r_0$',drive,'-'),(P/r0,'total production$/r_0$',S.SERIES[3],':'),
            (q,r'flux $\langle u\theta\rangle$',S.INK,'-'),(-D/r0,'$-$removal$/r_0$',S.SERIES[1],'--'))
    for axis in (bx,cx):
        for i,(a,label,col,ls) in enumerate(series):
            if axis is bx or i!=1: axis.plot(xl,wave(a,xl)/scale,label=label,color=col,ls=ls,lw=1.05)
        axis.axhline(0,color=S.GRID,lw=.55,zorder=0)
        axis.set(yticks=[-1,0,1,2], xlim=(0,1),ylim=(-1.15,3.20),xlabel=r'$x/\lambda$')
    bx.set_ylabel('fluxes, normalised\nby $|$drive$/r_0|$')
    bx.legend(loc='upper center',ncol=2,borderaxespad=.12)
    cx.tick_params(labelleft=False)
    xd,xq=((-np.angle(a)/(2*np.pi))%1 for a in (drv/r0,q))
    for axis in (bx,cx):
        for xx0,amplitude,mark,col in [(xd,1.,'o',drive),(xq,abs(q)/scale,'s',S.INK)]:
            axis.plot(xx0,amplitude,marker=mark,mfc='white',mec=col,ms=3.8,zorder=6)
    for xx0 in (xd,xq): cx.plot([xx0,xx0],[0,1.23],ls=':',lw=.65,color=S.MUTED)
    cx.annotate('',xy=(xq,1.28),xytext=(xd,1.28),arrowprops=dict(arrowstyle='->',lw=.8))
    cx.text((xd+xq)/2,1.68,'lag',ha='center')
    for xx0,amp,col in ((xd,1.,drive),(xq,abs(q)/scale,S.INK)):
        cx.annotate('',xy=(xx0,amp),xytext=(xx0,0),arrowprops=dict(arrowstyle='<->',color=col,lw=.8))
    cx.text(.48,1.88,r'rate: $\mathrm{Re}(-D/q)/r_0$',ha='left')
    cx.text(.48,1.02,r'gain: $|q|/|\mathrm{drive}/r_0|$',ha='left')
    S.save(fig,'fig01_overview',S.PAGE,
           sources=['fig01_slice.npz','fig01_slice.json','fig01_waveforms.npz','fig01_waveforms.json',str(C.DATA/SKETCH_RUN)],
           statement='Separate scalar cases share one velocity field. The prescribed mean with one wall-normal half-wave supplies the measured rate, gain and lag.')

if __name__=='__main__':
    main()
