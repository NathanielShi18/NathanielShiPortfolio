"""Blade element momentum model of a small propeller, plus a simple motor model.

Compares 5 inch props for the VTOL at the two points that matter:
  hover  : static thrust of a quarter of the weight per motor
  cruise : 16 m/s, a quarter of the drag per motor

Simplified on purpose: one chord shape for all props, NACA 4408 sections, no ESC
losses. Good for ranking props, not for absolute numbers. Not measured yet.

pip install numpy scipy aerosandbox
python propeller_model.py
"""
import csv
import numpy as np
import aerosandbox as asb
from scipy.optimize import brentq

RHO, MU, G = 1.2, 1.8e-5, 9.81
MASS = 1.935                      # kg, slider version with sensors
CRUISE_V, CRUISE_T = 16.0, 0.553  # m/s, N per motor
KV, R_MOTOR, I0 = 1700, 0.06, 1.1 # rpm/V, ohm, A
FULL_V = 21.0                     # V at the motor at full throttle on 6S
CHORD = 0.0135                    # m

# Section polars from NeuralFoil, on a grid of angle and Reynolds number
ALPHA = np.arange(-14, 26, 0.5)
RE = np.array([1.5e4, 3e4, 6e4, 1.2e5, 2.5e5])
_p = [asb.Airfoil("naca4408").get_aero_from_neuralfoil(alpha=ALPHA, Re=r, model_size="medium") for r in RE]
CL, CD = (np.array([p[k] for p in _p]) for k in ("CL", "CD"))


def polar(alpha, re):
    k = np.clip(np.interp(np.log(re), np.log(RE), np.arange(5)), 0, 3.999)
    i, f = int(k), k - int(k)
    return tuple((1 - f) * np.interp(alpha, ALPHA, t[i]) + f * np.interp(alpha, ALPHA, t[i + 1]) for t in (CL, CD))


def chord(x):
    return CHORD * (0.75 + 0.9 * x - 1.05 * x**2) / 0.86 if x < 0.95 else CHORD * 0.55


def bemt(d_in, pitch_in, blades, rpm, v):
    """Thrust (N) and shaft power (W)."""
    radius, pitch, w = d_in / 2 * 0.0254, pitch_in * 0.0254, rpm * np.pi / 30
    stations = np.linspace(0.18, 0.985, 18) * radius
    dr, thrust, torque = stations[1] - stations[0], 0.0, 0.0
    for r in stations:
        c, beta = chord(r / radius), np.arctan2(pitch, 2 * np.pi * r)
        solidity = blades * c / (2 * np.pi * r)

        def section(phi):
            cl, cd = polar(np.degrees(beta - phi), RHO * np.hypot(v, w * r) * c / MU)
            tip = np.exp(-np.clip(blades / 2 * (radius - r) / (r * max(np.sin(phi), 1e-3)), 1e-3, 30))
            loss = 2 / np.pi * np.arccos(tip)
            return cl * np.cos(phi) - cd * np.sin(phi), cl * np.sin(phi) + cd * np.cos(phi), loss

        def residual(phi):
            cn, ct, loss = section(phi)
            a = solidity * cn / (4 * loss * np.sin(phi) ** 2)
            b = solidity * ct / (4 * loss * np.sin(phi) * np.cos(phi))
            return np.sin(phi) * (1 - a) * w * r - v * np.cos(phi) * (1 + b)

        grid = np.linspace(0.004, 1.2, 120)
        val = np.array([residual(g) for g in grid])
        cross = np.where(val[1:] * val[:-1] < 0)[0]
        if not len(cross):
            continue
        phi = brentq(residual, grid[cross[0]], grid[cross[0] + 1])
        cn, ct, loss = section(phi)
        b = solidity * ct / (4 * loss * np.sin(phi) * np.cos(phi))
        speed = w * r / (1 + b) / np.cos(phi)
        q = 0.5 * RHO * speed**2 * c * blades * dr
        thrust += q * cn
        torque += q * ct * r
    return thrust, torque * w


def motor(shaft_w, rpm):
    """Electrical power (W), current (A), voltage (V)."""
    kt = 60 / (2 * np.pi * KV)
    amps = shaft_w / (rpm * np.pi / 30) / kt + I0 * np.clip(rpm / 25000, 0.4, 1.5)
    volts = rpm / KV + amps * R_MOTOR
    return volts * amps, amps, volts


def bisect(low, high, too_low, steps=22):
    for _ in range(steps):
        mid = (low + high) / 2
        low, high = (mid, high) if too_low(mid) else (low, mid)
    return mid


def compare(d, p, b):
    out = []
    for v, t in ((0.3, MASS * G / 4), (CRUISE_V, CRUISE_T)):
        rpm = bisect(2000, 45000, lambda m: bemt(d, p, b, m, v)[0] < t)
        out.append(4 * motor(bemt(d, p, b, rpm, v)[1], rpm)[0])
    rpm = bisect(3000, 40000, lambda m: motor(bemt(d, p, b, m, 0.3)[1], m)[2] < FULL_V)
    return *out, bemt(d, p, b, rpm, 0.3)[0] / G * 1000


if __name__ == "__main__":
    props = [("5x4.3x3 (used)", 5.0, 4.3, 3), ("5.1x3.5x3", 5.1, 3.5, 3), ("5.1x4.7x3", 5.1, 4.7, 3)]
    rows = [(n, *(round(x) for x in compare(d, p, b))) for n, d, p, b in props]
    head = ("prop", "hover_W_4_motors", "cruise_W_4_motors", "max_thrust_g_per_motor")
    with open("propeller_comparison.csv", "w", newline="") as f:
        csv.writer(f).writerows([head, *rows])
    for r in (head, *rows):
        print("{:<18}{:>18}{:>20}{:>24}".format(*r))
