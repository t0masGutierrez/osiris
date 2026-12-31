"""Energy and exact derivatives for the periodic 32-cell wave-1d Yee solution."""

import argparse
import math
from typing import NamedTuple


class Energy(NamedTuple):
    value: float
    d_amplitude: float
    d_dt: float


def wave_energy(step, amplitude=1.0, dt=0.125):
    """Return E2 and B3 energies and partial derivatives at a fixed step index."""
    if not isinstance(step, int) or step < 0:
        raise ValueError("step must be a nonnegative integer")
    if not math.isfinite(amplitude):
        raise ValueError("amplitude must be finite")
    if not 0 < dt <= 0.25:
        raise ValueError("wave-1d requires 0 < dt <= 0.25")

    # sin(omega * dt / 2) = (dt / dx) * sin(pi / cells)
    rate = math.sin(math.pi / 32) / 0.25
    half_phase = math.asin(dt * rate)
    average = math.cos(half_phase)
    d_half = rate / average
    phase = 2 * step * half_phase
    d_phase = 2 * step * d_half
    sine, cosine = math.sin(phase), math.cos(phase)

    def energy(field, d_field):
        # The integral of the squared spatial mode divided by two is 8/4.
        value = amplitude * field
        result = Energy(2 * value * value, 4 * value * field,
                        4 * value * d_field * amplitude)
        if not all(map(math.isfinite, result)):
            raise ValueError("energy or derivative exceeds the floating-point range")
        return result

    electric = energy(cosine, -sine * d_phase)
    # The integer-time B3 average also changes with dt.
    magnetic = energy(-average * sine,
                      dt * rate * d_half * sine - average * cosine * d_phase)
    return electric, magnetic


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--step", type=int, default=8)
    parser.add_argument("--amplitude", type=float, default=1.0)
    parser.add_argument("--dt", type=float, default=0.125)
    args = parser.parse_args()
    try:
        result = wave_energy(**vars(args))
    except (ValueError, OverflowError) as error:
        parser.error(str(error))
    print("field energy d_energy/d_amplitude d_energy/d_dt")
    for name, row in zip(("E2", "B3"), result):
        print(name, *row)
