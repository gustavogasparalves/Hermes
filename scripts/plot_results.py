from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation


# Constants / Constantes

AU = 149597870700.0
DAY = 86400.0

out = Path(__file__).resolve().parents[1] / "output"


# Fortran results / Resultados do Fortran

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

r = np.column_stack((d["x"], d["y"])) / AU

e = np.column_stack((d["ex"], d["ey"])) / AU

m = np.column_stack((d["mx"], d["my"])) / AU

colors = [
    "green",
    "firebrick",
    "purple"
]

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
    e[:, 0], e[:, 1],
    "--",
    label="Earth orbit"
)

q.plot(
    m[:, 0], m[:, 1],
    "--",
    label="Mars orbit"
)

q.scatter(
    0, 0,
    color="gold",
    s=90,
    label="Sun"
)

for i, (c, label) in enumerate(
    zip(colors, labels), 1
):

    x = r[leg == i]

    q.plot(
        *x.T,
        color=c,
        label=label
    )

    q.scatter(
        *x[-1],
        color=c,
        s=20
    )

q.set(
    title="Complete mission",
    xlabel="x [AU]",
    ylabel="y [AU]"
)

q.legend(fontsize=8)


# Gravity assists / Assistencias gravitacionais

for q, planet, radius, idx, name in [

    (ax[0, 1], e, 6371., enc[0], "Earth"),

    (ax[1, 0], m, 3389.5, enc[1], "Mars")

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
        label="Hermes"
    )

    q.add_patch(
        plt.Circle(
            (0, 0),
            radius,
            alpha=.4,
            label=name
        )
    )

    q.scatter(
        *rel[idx],
        s=25,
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
    label="Hermes"
)

q.add_patch(
    plt.Circle(
        (0, 0),
        6371.,
        alpha=.4,
        label="Earth"
    )
)

q.set(
    title="Final Earth orbit",
    xlabel="Relative x [km]",
    ylabel="Relative y [km]"
)

q.legend()

for q in ax.flat:

    q.set_aspect(
        "equal",
        adjustable="box"
    )

    q.grid(alpha=.25)

fig.savefig(
    out / "mission.png",
    dpi=200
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
    a["speed"] / 1000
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
    label="Earth"
)

q.semilogy(
    td,
    a["mars_distance"] / 1000,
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
    a["solar_energy"] / 1e6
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
            ls="--",
            color="gray",
            alpha=.5
        )


# Phase spaces / Espacos de fase

for j, axis in enumerate(("x", "y")):

    q = ax2[1, j]

    for i, c in enumerate(colors, 1):

        mask = leg == i

        q.plot(
            d[axis][mask] / AU,
            d["v" + axis][mask] / 1000,
            color=c
        )

    q.set(
        title="Phase space " + axis,
        xlabel=axis + " [AU]",
        ylabel="v" + axis + " [km/s]"
    )


# Final orbit altitude / Altitude da orbita final

q = ax2[1, 2]

mask = a["leg"] == 4

q.plot(
    (
        a["time"][mask]
        - a["time"][mask][0]
    ) / 60,
    a["earth_distance"][mask] / 1000 - 6371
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

for q in ax2.flat:

    q.grid(alpha=.25)

fig2.savefig(
    out / "mission_diagnostics.png",
    dpi=200
)


# =========================================
# ANIMATION / ANIMACAO
# =========================================

fig3, ax3 = plt.subplots(
    figsize=(9, 8)
)

ax3.plot(
    *e.T,
    "--",
    color="royalblue",
    alpha=.3
)

ax3.plot(
    *m.T,
    "--",
    color="orangered",
    alpha=.3
)

ax3.plot(
    *r.T,
    color="green",
    alpha=.18
)

ax3.scatter(
    0, 0,
    color="gold",
    s=100,
    label="Sun"
)

pe, = ax3.plot(
    [], [],
    "o",
    color="royalblue",
    label="Earth"
)

pm, = ax3.plot(
    [], [],
    "o",
    color="orangered",
    label="Mars"
)

ph, = ax3.plot(
    [], [],
    "o",
    color="green",
    label="Hermes"
)

trail, = ax3.plot(
    [], [],
    color="green",
    lw=1.4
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

ax3.grid(alpha=.25)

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


anim = FuncAnimation(
    fig3,
    update,
    frames=len(frames),
    interval=35,
    blit=False,
    repeat=True
)

plt.show()