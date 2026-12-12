"""Vertical bridge mode with an optional tuned mass damper. SI units throughout."""
import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.linalg import eigh
from scipy.optimize import differential_evolution

MASS = 20_000.0
FREQUENCY = 2.0
OMEGA = 2 * np.pi * FREQUENCY
STIFFNESS = MASS * OMEGA**2
DAMPING = 2 * 0.02 * MASS * OMEGA
FORCE = 30_000.0
GRID = np.linspace(0.5, 3.5, 601)


def matrices(r=0.05, tuning=1.0, damping=0.10):
    """Return mass, damping and stiffness. Tuning = absorber Hz / bridge Hz."""
    if not np.isfinite([r, tuning, damping]).all() or r < 0 or tuning <= 0 or damping < 0:
        raise ValueError("Use finite nonnegative mass and damping ratios and positive tuning.")
    if r == 0:
        return tuple(np.array([[value]]) for value in (MASS, DAMPING, STIFFNESS))
    m = r * MASS
    omega_t = OMEGA * tuning

    def coupled(deck, link):
        return np.array([[deck + link, -link], [-link, link]])

    return np.diag([MASS, m]), coupled(DAMPING, 2*damping*m*omega_t), coupled(STIFFNESS, m*omega_t**2)


def modes(r, tuning=1.0):
    """Undamped normal frequencies (Hz), low to high."""
    mass, _, stiffness = matrices(r, tuning)
    return np.sqrt(eigh(stiffness, mass, eigvals_only=True)) / (2*np.pi)


def response(frequencies, r=0.05, tuning=1.0, damping=0.10):
    """Complex absolute displacement per newton. Last axis selects deck or absorber."""
    mass, loss, spring = matrices(r, tuning, damping)
    f = np.asarray(frequencies, dtype=float)
    if not np.isfinite(f).all() or np.any(f < 0):
        raise ValueError("Frequency must be finite and nonnegative.")
    omega = (2*np.pi*f)[..., None, None]
    dynamic = spring - omega**2 * mass + 1j*omega*loss
    # A column RHS works for scalar and batched solves on NumPy 1.x and 2.x.
    rhs = np.zeros_like(dynamic[..., :1])
    rhs[..., 0, 0] = 1
    return np.linalg.solve(dynamic, rhs)[..., 0]


def peak(r=0.05, tuning=1.0, damping=0.10, grid=GRID):
    magnitude = np.abs(response(grid, r, tuning, damping)[..., 0])
    index = np.argmax(magnitude)
    return grid[index], magnitude[index]


def simulate(r=0.05, tuning=1.0, damping=0.10, drive=FREQUENCY, rate=200):
    """Start from rest. Return time, deck acceleration and its 40–60 s RMS."""
    if not np.isfinite(drive) or drive <= 0 or not isinstance(rate, int) or rate < 20:
        raise ValueError("Use positive drive frequency and integer sample rate >= 20 Hz.")
    mass, loss, spring = matrices(r, tuning, damping)
    n = len(mass)
    inverse_masses = 1 / np.diag(mass)
    load = np.zeros(n)
    load[0] = FORCE

    def derivative(t, state):
        position, velocity = state[:n], state[n:]
        forces = load * np.cos(2*np.pi*drive*t) - loss @ velocity - spring @ position
        return np.concatenate((velocity, forces * inverse_masses))

    times = np.linspace(0, 60, 60*rate + 1)
    solution = solve_ivp(derivative, (0, 60), np.zeros(2*n), t_eval=times,
                         method="DOP853", rtol=1e-10, atol=1e-12)
    if not solution.success:
        raise RuntimeError(solution.message)
    displacement, velocity = solution.y[:n], solution.y[n:]
    net = FORCE*np.cos(2*np.pi*drive*times) - spring[0] @ displacement - loss[0] @ velocity
    acceleration = net / MASS
    window = times >= 40
    rms = np.sqrt(trapezoid(acceleration[window]**2, times[window]) / 20)
    return times, acceleration, rms


def optimise():
    """Minimise the largest sampled displacement compliance at fixed 5% mass."""
    result = differential_evolution(
        lambda params: peak(0.05, *params)[1] * STIFFNESS,
        bounds=[(0.85, 1.10), (0.01, 0.30)], seed=42, tol=1e-8,
    )
    if not result.success:
        raise RuntimeError(result.message)
    return result.x


if __name__ == "__main__":
    print("Bare bridge: 2.000000 Hz (one mode)")
    print("Mass ratio    Higher (Hz)    Lower (Hz)")
    for percent in range(1, 11):
        low, high = modes(percent/100)
        print(f"{percent:>9}%    {high:>11.6f}    {low:>10.6f}")
    frequency, compliance = peak()
    print(f"Peak: {frequency:.3f} Hz, {compliance:.8e} m/N")
    print(f"Deck RMS, 40–60 s: {simulate()[2]:.6f} m/s²")
    tuning, damping = optimise()
    print(f"Extension: tuning {tuning:.6f}, damping {damping:.6f}, peak {peak(0.05, tuning, damping)[1]:.8e} m/N")
