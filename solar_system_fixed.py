"""
N-body solar system simulation.

Every body attracts every other body (Newtonian gravity), integrated with the
symplectic velocity-Verlet scheme. Units: AU, day, solar mass.

    python solar_system.py                 # animate the inner planets
    python solar_system.py --view full     # all planets out to Neptune
    python solar_system.py --halley        # add Halley's comet (retrograde, e = 0.967)
    python solar_system.py --check         # headless accuracy test (no window)
    python solar_system.py --save out.gif --frames 300

Needs: numpy, matplotlib.
Planets start at perihelion on their real orbits (not at today's real positions).
"""
import argparse
from collections import deque
import numpy as np

K = 0.01720209895   # Gaussian gravitational constant (AU^1.5 / (day * Msun^0.5))
G = K * K           # AU^3 / (Msun * day^2)

# name, semi-major axis (AU), eccentricity, longitude of perihelion (deg), mass (Msun), colour
PLANETS = [
    ("Mercury", 0.3871, 0.2056, 77.46, 1.66e-7, "#b1b1b1"),
    ("Venus", 0.7233, 0.0068, 131.53, 2.45e-6, "#e8c07d"),
    ("Earth", 1.0000, 0.0167, 102.94, 3.04e-6, "#4f9df7"),
    ("Mars", 1.5237, 0.0934, 336.04, 3.23e-7, "#e2572b"),
    ("Jupiter", 5.2026, 0.0484, 14.75, 9.55e-4, "#d9a066"),
    ("Saturn", 9.5549, 0.0539, 92.43, 2.86e-4, "#e5d29a"),
    ("Uranus", 19.2184, 0.0473, 170.96, 4.37e-5, "#7de3e8"),
    ("Neptune", 30.1104, 0.0086, 44.97, 5.15e-5, "#4064e0"),
]
HALLEY = ("Halley", 17.834, 0.9671, 112.0, 1e-16, "#ffffff")  # orbits backwards


def build(halley=False):
    rows = PLANETS + ([HALLEY] if halley else [])
    names, colors = ["Sun"], ["#ffd84d"]
    mass = [1.0]
    pos, vel = [np.zeros(3)], [np.zeros(3)]
    for name, a, e, varpi, m, color in rows:
        r = a * (1 - e)                                   # start at perihelion
        v = np.sqrt(G * (1 + m) * (1 + e) / r)            # vis-viva speed there
        if name == "Halley":
            v = -v                                        # retrograde
        th = np.radians(varpi)
        pos.append(r * np.array([np.cos(th), np.sin(th), 0.0]))
        vel.append(v * np.array([-np.sin(th), np.cos(th), 0.0]))
        mass.append(m); names.append(name); colors.append(color)
    pos, vel, mass = np.array(pos), np.array(vel), np.array(mass)
    pos -= (mass[:, None] * pos).sum(0) / mass.sum()      # move to barycentre frame
    vel -= (mass[:, None] * vel).sum(0) / mass.sum()
    return names, colors, mass, pos, vel


def accel(pos, mass):
    d = pos[None, :, :] - pos[:, None, :]                 # d[i, j] = r_j - r_i
    r2 = (d ** 2).sum(-1)
    np.fill_diagonal(r2, np.inf)
    return G * ((mass[None, :, None] * d) / r2[..., None] ** 1.5).sum(1)


def step(pos, vel, acc, mass, dt):
    """One velocity-Verlet step (in place). Returns the new acceleration."""
    vel += 0.5 * dt * acc
    pos += dt * vel
    acc = accel(pos, mass)
    vel += 0.5 * dt * acc
    return acc


def energy(pos, vel, mass):
    ke = 0.5 * (mass * (vel ** 2).sum(1)).sum()
    d = np.linalg.norm(pos[:, None] - pos[None, :], axis=-1)
    iu = np.triu_indices(len(mass), 1)
    return ke - G * (mass[:, None] * mass[None, :])[iu].__truediv__(d[iu]).sum()


def angular_momentum(pos, vel, mass):
    return np.linalg.norm((mass[:, None] * np.cross(pos, vel)).sum(0))


def measure_period(t, rel):
    """Orbital period from upward crossings of the x-axis (relative to the Sun)."""
    x, y = rel[:, 0], rel[:, 1]
    idx = np.where((y[:-1] < 0) & (y[1:] >= 0) & (x[:-1] > 0))[0]
    tc = t[idx] + (-y[idx]) / (y[idx + 1] - y[idx]) * (t[idx + 1] - t[idx])
    return np.diff(tc).mean() if len(tc) >= 2 else float("nan")


def check(dt, years, halley):
    names, _, mass, pos, vel = build(halley)
    n = int(years * 365.25 / dt)
    acc = accel(pos, mass)
    e0, l0 = energy(pos, vel, mass), angular_momentum(pos, vel, mass)
    t = np.arange(n + 1) * dt
    track = {nm: np.zeros((n + 1, 3)) for nm in ("Earth", "Jupiter")}
    for i in range(n + 1):
        for nm in track:
            track[nm][i] = pos[names.index(nm)] - pos[0]
        if i < n:  # Do not advance one extra step beyond the final timestamp.
            acc = step(pos, vel, acc, mass, dt)
    print(f"Simulated {years} years, dt = {dt} day, {len(names)} bodies")
    print(f"Energy drift:           {abs((energy(pos, vel, mass) - e0) / e0):.2e} (relative)")
    print(f"Angular momentum drift: {abs(angular_momentum(pos, vel, mass) / l0 - 1):.2e} (relative)")
    for nm, ref in (("Earth", 365.256), ("Jupiter", 4332.59)):
        p = measure_period(t, track[nm])
        print(f"{nm:8s} period: {p:9.2f} d   (real {ref:9.2f} d, error {abs(p / ref - 1) * 100:.2f}%)")


def animate(args):
    import matplotlib
    if args.save:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter

    names, colors, mass, pos, vel = build(args.halley)
    dt = args.dt or (0.25 if args.halley else 1.0)
    per_frame = args.speed or (2 if args.view == "inner" else 40)
    lim = 1.8 if args.view == "inner" else (38 if args.halley else 33)
    trail_len = 400 if args.view == "inner" else 800
    acc = accel(pos, mass)

    fig, ax = plt.subplots(figsize=(7, 7), facecolor="black")
    ax.set_facecolor("black"); ax.set_aspect("equal")
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
    ax.tick_params(colors="gray"); [s.set_color("#333") for s in ax.spines.values()]
    ax.set_xlabel("AU", color="gray")
    sizes = [90] + [22 if m > 1e-5 else 12 for m in mass[1:]]
    dots = ax.scatter(pos[:, 0], pos[:, 1], s=sizes, c=colors, zorder=3)
    trails = [deque(maxlen=trail_len) for _ in names]
    lines = [ax.plot([], [], color=c, lw=0.8, alpha=0.7)[0] for c in colors]
    label = ax.text(0.02, 0.96, "", transform=ax.transAxes, color="white", va="top")
    ax.set_title("N-body solar system (velocity Verlet)", color="white")
    state = {"t": 0.0, "acc": acc}

    def update(_):
        for _ in range(per_frame):
            state["acc"] = step(pos, vel, state["acc"], mass, dt)
            state["t"] += dt
        dots.set_offsets(pos[:, :2])
        for i, tr in enumerate(trails):
            tr.append(pos[i, :2].copy())
            arr = np.array(tr)
            lines[i].set_data(arr[:, 0], arr[:, 1])
        label.set_text(f"t = {state['t'] / 365.25:6.2f} years")
        return [dots, label, *lines]

    ani = FuncAnimation(fig, update, frames=args.frames, interval=20, blit=False,
                        repeat=False, cache_frame_data=False)
    if args.save:
        ani.save(args.save, writer=PillowWriter(fps=30))
        print("saved", args.save)
    else:
        plt.show()


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="N-body solar system simulation")
    ap.add_argument("--view", choices=["inner", "full"], default="inner")
    ap.add_argument("--halley", action="store_true", help="add Halley's comet")
    ap.add_argument("--dt", type=float, default=None, help="time step in days")
    ap.add_argument("--speed", type=int, default=None, help="integration steps per frame")
    ap.add_argument("--frames", type=int, default=None, help="stop after N frames")
    ap.add_argument("--save", metavar="FILE.gif", help="save animation instead of showing it")
    ap.add_argument("--check", action="store_true", help="headless accuracy test")
    ap.add_argument("--years", type=float, default=36.0, help="length of --check run")
    a = ap.parse_args()
    if a.check:
        check(a.dt or (0.25 if a.halley else 1.0), a.years, a.halley)
    else:
        if a.save and a.frames is None:
            a.frames = 300
        animate(a)
