from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation


# =========================================
# VISUAL SETTINGS / CONFIGURACOES VISUAIS
# =========================================

BACKGROUND = "#0d1117"
FOREGROUND = "#e6edf3"
GRID = "#30363d"

EARTH = "#58a6ff"
MARS = "#f0883e"
SUN = "#e3b341"
HERMES = "#3fb950"

colors = [
    "#3fb950",
    "#ff7b72",
    "#bc8cff"
]

plt.rcParams.update({

    "figure.facecolor": BACKGROUND,
    "axes.facecolor": BACKGROUND,
    "savefig.facecolor": BACKGROUND,
    "savefig.edgecolor": BACKGROUND,

    "text.color": FOREGROUND,
    "axes.labelcolor": FOREGROUND,
    "axes.titlecolor": FOREGROUND,
    "axes.edgecolor": "#8b949e",

    "xtick.color": "#c9d1d9",
    "ytick.color": "#c9d1d9",

    "grid.color": GRID,
    "grid.alpha": 0.65,
    "grid.linewidth": 0.6,

    "legend.facecolor": "#161b22",
    "legend.edgecolor": GRID,
    "legend.labelcolor": FOREGROUND,
    "legend.framealpha": 1.0,

    "font.family": "DejaVu Sans",
    "font.size": 10,

    "axes.titlesize": 13,
    "axes.titleweight": "medium",
    "axes.labelsize": 10,

    "lines.linewidth": 1.5,

    "axes.prop_cycle": plt.cycler(color=[
        EARTH,
        MARS,
        HERMES,
        "#ff7b72",
        "#bc8cff"
    ])
})


# =========================================
# CONSTANTS / CONSTANTES
# =========================================

AU = 149597870700.0
DAY = 86400.0

out = Path(__file__).resolve().parents[1] / "output"


# =========================================
# FORTRAN RESULTS / RESULTADOS DO FORTRAN
# =========================================

d = np.genfromtxt(
    out / "mission.csv",
    delimiter=",",
    names=True
)

a = np.genfromtxt(
    out / "mission_diagnostics.csv",
    delimiter=",",
    names=True
)

leg = d["leg"].astype(int)

t = d["time"] / DAY

r = np.column_stack(
    (d["x"], d["y"])
) / AU

e = np.column_stack(
    (d["ex"], d["ey"])
) / AU

m = np.column_stack(
    (d["mx"], d["my"])
) / AU

labels = [
    "Mars - Earth",
    "Earth - Mars",
    "Mars - Earth (final)"
]

enc = [
    np.flatnonzero(leg == i)[-1]
    for i in (1, 2, 3)
]


# =========================================
# MISSION GEOMETRY / GEOMETRIA DA MISSAO
# =========================================

fig, ax = plt.subplots(
    2, 2,
    figsize=(13, 10),
    constrained_layout=True
)


# Complete mission / Missao completa

q = ax[0, 0]

q.plot(
    e[:, 0],
    e[:, 1],
    "--",
    color=EARTH,
    alpha=0.65,
    linewidth=1.0,
    label="Earth orbit"
)

q.plot(
    m[:, 0],
    m[:, 1],
    "--",
    color=MARS,
    alpha=0.65,
    linewidth=1.0,
    label="Mars orbit"
)

q.scatter(
    0, 0,
    color=SUN,
    s=90,
    zorder=5,
    label="Sun"
)

for i, (c, label) in enumerate(
    zip(colors, labels), 1
):

    x = r[leg == i]

    q.plot(
        *x.T,
        color=c,
        linewidth=1.6,
        label=label
    )

    q.scatter(
        *x[-1],
        color=c,
        s=25,
        zorder=5
    )

q.set(
    title="Complete mission",
    xlabel="x [AU]",
    ylabel="y [AU]"
)

q.legend(fontsize=8)


# Gravity assists / Assistencias gravitacionais

for q, planet, radius, idx, name, color in [

    (
        ax[0, 1],
        e,
        6371.,
        enc[0],
        "Earth",
        EARTH
    ),

    (
        ax[1, 0],
        m,
        3389.5,
        enc[1],
        "Mars",
        MARS
    )

]:

    rel = (r - planet) * AU / 1000

    mask = (
        (abs(t - t[idx]) <= 2)
        & (
            np.linalg.norm(rel, axis=1)
            <= 4 * np.linalg.norm(rel[idx])
        )
    )

    q.plot(
        *rel[mask].T,
        color=HERMES,
        linewidth=1.8,
        label="Hermes"
    )

    q.add_patch(
        plt.Circle(
            (0, 0),
            radius,
            facecolor=color,
            edgecolor=color,
            alpha=0.65,
            label=name
        )
    )

    q.scatter(
        *rel[idx],
        color=FOREGROUND,
        s=30,
        zorder=5,
        label="Encounter"
    )

    q.set(
        title=name + " flyby",
        xlabel="Relative x [km]",
        ylabel="Relative y [km]"
    )

    q.legend(fontsize=8)


# Final Earth orbit / Orbita terrestre final

q = ax[1, 1]

rel = (
    r[leg == 4] - e[leg == 4]
) * AU / 1000

q.plot(
    *rel.T,
    color=HERMES,
    linewidth=1.6,
    zorder=3,
    label="Hermes"
)

q.add_patch(
    plt.Circle(
        (0, 0),
        6371.,
        facecolor=EARTH,
        edgecolor=EARTH,
        alpha=0.55,
        label="Earth"
    )
)

q.set(
    title="Final Earth orbit",
    xlabel="Relative x [km]",
    ylabel="Relative y [km]"
)

q.legend(fontsize=8)


# Plot settings / Configuracoes dos graficos

for q in ax.flat:

    q.set_aspect(
        "equal",
        adjustable="box"
    )

    q.grid(alpha=0.65)

    q.set_axisbelow(True)

fig.savefig(
    out / "mission.png",
    dpi=200,
    facecolor=BACKGROUND,
    bbox_inches="tight"
)


# =========================================
# DIAGNOSTICS / DIAGNOSTICOS
# =========================================

fig2, ax2 = plt.subplots(
    2, 3,
    figsize=(15, 8),
    constrained_layout=True
)

td = a["time"] / DAY


# Heliocentric speed / Velocidade heliocentrica

q = ax2[0, 0]

q.plot(
    td,
    a["speed"] / 1000,
    color=HERMES
)

q.set(
    title="Heliocentric speed",
    xlabel="Time [days]",
    ylabel="Speed [km/s]"
)


# Planet distances / Distancias planetarias

q = ax2[0, 1]

q.semilogy(
    td,
    a["earth_distance"] / 1000,
    color=EARTH,
    label="Earth"
)

q.semilogy(
    td,
    a["mars_distance"] / 1000,
    color=MARS,
    label="Mars"
)

q.set(
    title="Planet distances",
    xlabel="Time [days]",
    ylabel="Center distance [km]"
)

q.legend()


# Specific energy / Energia especifica

q = ax2[0, 2]

q.plot(
    td,
    a["solar_energy"] / 1e6,
    color="#bc8cff"
)

q.set(
    title="Solar specific energy",
    xlabel="Time [days]",
    ylabel="Energy [km²/s²]"
)


# Encounter markers / Marcadores dos encontros

for q in ax2[0]:

    for idx in enc:

        q.axvline(
            t[idx],
            linestyle="--",
            color="#8b949e",
            linewidth=0.8,
            alpha=0.65
        )


# Phase spaces / Espacos de fase

for j, axis in enumerate(("x", "y")):

    q = ax2[1, j]

    for i, c in enumerate(colors, 1):

        mask = leg == i

        q.plot(
            d[axis][mask] / AU,
            d["v" + axis][mask] / 1000,
            color=c,
            label=labels[i-1]
        )

    q.set(
        title="Phase space " + axis,
        xlabel=axis + " [AU]",
        ylabel="v" + axis + " [km/s]"
    )

    q.legend(fontsize=7)


# Final orbit altitude / Altitude da orbita final

q = ax2[1, 2]

mask = a["leg"] == 4

q.plot(
    (
        a["time"][mask]
        - a["time"][mask][0]
    ) / 60,
    a["earth_distance"][mask] / 1000 - 6371,
    color=EARTH
)

q.set(
    title="Final orbit altitude",
    xlabel="Time after capture [min]",
    ylabel="Altitude [km]"
)

q.ticklabel_format(
    axis="y",
    style="plain",
    useOffset=False
)


# Plot settings / Configuracoes dos graficos

for q in ax2.flat:

    q.grid(alpha=0.65)

    q.set_axisbelow(True)

fig2.savefig(
    out / "mission_diagnostics.png",
    dpi=200,
    facecolor=BACKGROUND,
    bbox_inches="tight"
)


# =========================================
# ANIMATION / ANIMACAO
# =========================================

fig3, ax3 = plt.subplots(
    figsize=(9, 8),
    constrained_layout=True
)


# Earth orbit / Orbita terrestre

ax3.plot(
    *e.T,
    "--",
    color=EARTH,
    linewidth=1.0,
    alpha=0.45
)


# Mars orbit / Orbita marciana

ax3.plot(
    *m.T,
    "--",
    color=MARS,
    linewidth=1.0,
    alpha=0.45
)


# Reference trajectory / Trajetoria de referencia

ax3.plot(
    *r.T,
    color=HERMES,
    linewidth=1.0,
    alpha=0.18
)


# Sun / Sol

ax3.scatter(
    0, 0,
    color=SUN,
    s=120,
    zorder=5,
    label="Sun"
)


# Earth / Terra

pe, = ax3.plot(
    [], [],
    "o",
    color=EARTH,
    markersize=8,
    zorder=6,
    label="Earth"
)


# Mars / Marte

pm, = ax3.plot(
    [], [],
    "o",
    color=MARS,
    markersize=7,
    zorder=6,
    label="Mars"
)


# Spacecraft / Espaconave

ph, = ax3.plot(
    [], [],
    "o",
    color=HERMES,
    markeredgecolor=FOREGROUND,
    markeredgewidth=0.5,
    markersize=5,
    zorder=7,
    label="Hermes"
)


# Spacecraft trajectory / Trajetoria da espaconave

trail, = ax3.plot(
    [], [],
    color=HERMES,
    linewidth=1.6,
    zorder=4
)

status = ax3.set_title("Hermes")

ax3.set(
    xlabel="x [AU]",
    ylabel="y [AU]"
)

ax3.set_aspect(
    "equal",
    adjustable="box"
)

ax3.grid(alpha=0.65)

ax3.set_axisbelow(True)

ax3.legend(loc="upper right")


# Uniform animation time
# Tempo uniforme da animacao

t_unique, ix = np.unique(
    t,
    return_index=True
)

frames = np.linspace(
    t_unique[0],
    t[enc[2]],
    1000
)


# Visual interpolation / Interpolacao visual

def interpolate(q):

    return np.column_stack([

        np.interp(
            frames,
            t_unique,
            q[ix, j]
        )

        for j in (0, 1)

    ])


re, rm, rh = map(
    interpolate,
    (e, m, r)
)


# Animation update / Atualizacao da animacao

def update(i):

    for artist, q in (

        (pe, re),
        (pm, rm),
        (ph, rh)

    ):

        artist.set_data(
            [q[i, 0]],
            [q[i, 1]]
        )

    trail.set_data(
        rh[:i+1, 0],
        rh[:i+1, 1]
    )

    k = min(
        np.searchsorted(
            t[enc],
            frames[i],
            side="right"
        ),
        2
    )

    status.set_text(
        f"Hermes | Day {frames[i]:.1f} | {labels[k]}"
    )

    return pe, pm, ph, trail, status


# Animation settings / Configuracoes da animacao

anim = FuncAnimation(
    fig3,
    update,
    frames=len(frames),
    interval=35,
    blit=False,
    repeat=True
)


# =========================================
# DISPLAY / EXIBICAO
# =========================================

plt.show()