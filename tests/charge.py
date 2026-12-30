"""Check local and total charge conservation for a moving electron cloud."""

from pathlib import Path
import struct


def read_grid(path):
    """Read a single chunk of 1D floating-point data from a serial ZDF1 file."""
    data = path.read_bytes()
    if data[:4] != b"ZDF1":
        raise ValueError(f"Invalid ZDF signature in {path}")
    offset = 4
    grid = values = None
    while offset < len(data):
        # Record names are padded to a multiple of four bytes.
        kind, size = struct.unpack_from("<II", data, offset)
        offset += 8 + ((size + 3) // 4) * 4
        length, = struct.unpack_from("<Q", data, offset)
        offset += 8
        body = data[offset:offset + length]
        if len(body) != length:
            raise ValueError(f"Truncated record in {path}")
        offset += length
        if kind == 0x110000:  # Start of a chunked dataset.
            grid, dtype, dimensions, n = struct.unpack("<IIIQ", body)
            if dimensions != 1 or dtype not in (9, 10) or n == 0:
                raise ValueError(f"Expected a 1D floating-point grid in {path}")
        elif kind == 0x120000:  # Dataset ID, count, start and stride.
            chunk = struct.unpack_from("<IQQQ", body)
            if grid is None or values is not None or chunk != (grid, n, 0, 1):
                raise ValueError(f"Expected one complete grid in {path}")
            fmt = "f" if dtype == 9 else "d"
            values = struct.unpack(f"<{n}{fmt}", body[28:])
        elif kind == 0x130000 and values is not None:
            return values
    raise ValueError(f"Missing or incomplete dataset in {path}")


def check_charge(test):
    deck = Path(__file__).resolve().parents[1] / "decks/test/charge-1d"
    (test.directory / "os-stdin").write_bytes(deck.read_bytes())
    test.run_case(Path.cwd() / "bin/osiris-1D.e", test.directory, [],
                  "Osiris run completed normally")
    output = test.directory / "MS"
    # The initial profile is a unit-height triangle of width 1 and a unit square.
    # The electron charge is negative. The grid data have single precision.
    dx, dt = 0.25, 0.125
    tolerance = 2e-6
    for step in range(9):
        rho = read_grid(output / f"DENSITY/electrons/charge/charge-electrons-{step:06d}.zdf")
        test.assertEqual(len(rho), 32)
        test.assertAlmostEqual(sum(rho) * dx, -1.5, delta=tolerance, msg=f"step {step}")
        if step:
            # J at step n describes the move from n-1 to n. Index -1 wraps
            # across the periodic boundary at the first cell.
            current = read_grid(output / f"FLD/j1/j1-{step:06d}.zdf")
            test.assertEqual(len(current), 32)
            for i in range(32):
                residual = rho[i] - previous[i] + dt / dx * (current[i] - current[i - 1])
                test.assertLessEqual(abs(residual), tolerance, f"step {step}, cell {i}")
        previous = rho
    # A stationary cloud would also conserve charge. Require transport across x = 0.
    test.assertLess(rho[1], -0.5)
