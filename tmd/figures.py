"""Regenerate the lesson figures and the slow-motion comparison with Python."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.patches import Rectangle
from bridge import FORCE, FREQUENCY, GRID, modes, optimise, response, simulate

HERE = Path(__file__).resolve().parent
INK, BLUE, GREEN, ORANGE = "#132e43", "#365eaa", "#00796c", "#bc5118"


def chart(xlabel, ylabel):
    fig, ax = plt.subplots(figsize=(9, 4.35), layout="constrained")
    ax.set(xlabel=xlabel, ylabel=ylabel)
    ax.spines[["right","top"]].set_visible(False)
    ax.grid(color="#dfe7ea", linewidth=.7)
    ax.set_axisbelow(True)
    return fig, ax


def mode_plot():
    fig, ax = chart("Added mass / deck modal mass (%)", "Undamped frequency (Hz)")
    ratios = np.arange(1, 11)
    low, high = np.array([modes(i/100) for i in ratios]).T
    ax.axhline(FREQUENCY, color=INK, linestyle=":", label="Bare bridge")
    ax.scatter([0], [FREQUENCY], color=INK, zorder=3)
    ax.plot(ratios, low, "o-", color=GREEN, label="Lower mode · same direction")
    ax.plot(ratios, high, "s-", color=BLUE, label="Higher mode · opposite directions")
    ax.set_xticks(np.arange(11))
    ax.axvline(5, color=INK, alpha=.25)
    ax.legend(frameon=True, framealpha=1, edgecolor="white", loc="center right")
    return fig


def sweep_plot(tuning, damping):
    fig, ax = chart("Forcing frequency (Hz)", "Deck displacement per force (µm/N)")
    for args, label, color, style in [
        ((0,), "Bare bridge", INK, "--"),
        ((.05,), "Assigned 5% design", ORANGE, "-"),
        ((.05, tuning, damping), "Minimised grid peak", GREEN, "-")]:
        amplitude = np.abs(response(GRID, *args)[:, 0])*1e6
        ax.plot(GRID, amplitude, style, color=color, lw=2.2, label=label)
        index = amplitude.argmax()
        ax.scatter(GRID[index], amplitude[index], color=color, zorder=3)
    ax.set(xlim=(.5, 3.5), ylim=(0, 8.5))
    ax.legend(frameon=False)
    return fig


def record_plot():
    t, a, rms = simulate()
    fig, (ax, zoom) = plt.subplots(1, 2, figsize=(9, 4.1), layout="constrained",
                                   gridspec_kw={"width_ratios":[1.4, 1]})
    ax.plot(t, a, lw=.7, color=BLUE)
    ax.axvspan(40, 60, color=ORANGE, alpha=.18)
    ax.set(xlim=(0,60), ylabel="Deck acceleration (m/s²)", title="From rest · shaded RMS window")
    zoom.plot(t, a, lw=2, color=BLUE)
    zoom.axhline(rms, color=ORANGE, ls="--", label=f"RMS = {rms:.3f} m/s²")
    zoom.set(xlim=(59,60), ylim=(-6,8), title="Final second · two cycles")
    zoom.legend(loc="upper center", frameon=False)
    for panel in (ax, zoom):
        panel.set_xlabel("Time (s)")
        panel.spines[["right","top"]].set_visible(False)
        panel.axhline(0, color=INK, lw=.5)
    return fig


def motion(r=.05, drive=2., tuning=1., damping=.10):
    """Absolute phasors share a scale. A fixed number of frames represents one cycle."""
    if r <= 0:
        raise ValueError("Select a positive absorber mass for the paired animation.")
    phasors = FORCE * np.r_[response(drive, 0), response(drive, r, tuning, damping)]
    fig, ax = plt.subplots(figsize=(9, 4.1))
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    ax.set(xlim=(0, 10), ylim=(0, 5))
    ax.axis("off")
    for x, title in [(2.5,"Bare bridge"), (7.5,f"Bridge + {100*r:g}% absorber")]:
        ax.text(x, 4.6, title, ha="center", color=INK, fontsize=15, weight="bold")
        ax.plot([x-2,x+2], [3,3], ls=":", color="#91aaba")
        for side in [-1,1]:
            pole = x + 1.93*side
            ax.plot([pole,pole],[1.1,4.15], color="#9eb1bd", lw=4)
    decks = [ax.add_patch(Rectangle((x-1.88,3),3.76,.12,color=c))
             for x,c in [(2.5,BLUE),(7.5,GREEN)]]
    block = ax.add_patch(Rectangle((7.08,1),.84,.38,color=ORANGE))
    spring, = ax.plot([], [], lw=2, color=INK)
    labels = [ax.text(x,.56,"",color=c,fontsize=12,ha="center")
              for x,c in [(2.5,BLUE),(7.5,GREEN)]]
    ax.text(5,.15,f"Steady motion at {drive:g} Hz   ·   shared displacement scale   ·   one cycle in 3 s",
            ha="center", color=INK, fontsize=10)
    scale = min(.85/np.max(abs(phasors)), .93/max(abs(phasors[2]-phasors[1]),1e-12))

    def update(frame):
        values = np.real(phasors * np.exp(2j*np.pi*frame/60))
        bare, deck, absorber = values
        for panel, dy in zip(decks, values[:2]):
            panel.set_y(3 - scale*dy - .06)
        block.set_y(1.55 - scale*absorber - .19)
        spring.set_data(7.5 + np.array([0,.13,-.13,.13,-.13,.13,-.13,.13,0]),
                        np.linspace(3-scale*deck-.06, 1.55-scale*absorber+.19,9))
        labels[0].set_text(f"Deck  {1000*bare:+.1f} mm")
        labels[1].set_text(f"Deck  {1000*deck:+.1f} mm   /   mass  {1000*absorber:+.1f} mm")

    return FuncAnimation(fig, update, frames=60, interval=50, repeat=True)


if __name__ == "__main__":
    for name, fig in [("modes", mode_plot()), ("response", sweep_plot(*optimise())),
                      ("acceleration", record_plot())]:
        fig.savefig(HERE / (name + ".png"), dpi=160)
        plt.close(fig)
    animation = motion()
    animation.save(HERE / "motion.gif", writer=PillowWriter(fps=20), dpi=100)
