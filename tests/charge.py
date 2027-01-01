"""Check local and total charge conservation for a moving electron cloud."""

from pathlib import Path
import struct


def read_grid(path, shape=None):
    """Read a ZDF1 grid split only along its last (slowest) axis."""
    data = path.read_bytes()
    if data[:4] != b"ZDF1":
        raise ValueError(f"Invalid ZDF signature in {path}")
    offset = 4
    grid = None
    slabs = {}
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
            grid, dtype, dimensions = struct.unpack_from("<III", body)
            if dimensions != (len(shape) if shape else 1) or dtype not in (9, 10):
                raise ValueError(f"Unexpected grid type in {path}")
            counts = struct.unpack("<" + "Q" * dimensions, body[12:])
            if not all(counts) or (shape and counts != shape):
                raise ValueError(f"Unexpected grid size in {path}")
            slabs.clear()
        elif kind == 0x120000:  # Dataset ID, count, start and stride.
            if grid is None:
                raise ValueError(f"Unexpected chunk in {path}")
            header = struct.Struct("<I" + "QQQ" * dimensions)
            fields = header.unpack_from(body)
            depth = fields[dimensions]
            start = fields[2 * dimensions]
            expected = ((grid,) + counts[:-1] + (depth,) + (0,) * (dimensions - 1)
                        + (start,) + (1,) * dimensions)
            if (fields != expected or not depth or start + depth > counts[-1]
                    or start in slabs):
                raise ValueError(f"Invalid slab in {path}")
            fmt = "f" if dtype == 9 else "d"
            n = depth
            for count in counts[:-1]:
                n *= count
            slabs[start] = (depth, struct.unpack(f"<{n}{fmt}", body[header.size:]))
        elif kind == 0x130000 and slabs:
            if len(slabs) == 1 and 0 in slabs and slabs[0][0] == counts[-1]:
                return slabs[0][1]
            values = []
            next_start = 0
            for start, (depth, block) in sorted(slabs.items()):
                if start != next_start:
                    raise ValueError(f"Gap or overlap in {path}")
                values.extend(block)
                next_start += depth
            if next_start == counts[-1]:
                return tuple(values)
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


def check_charge_3d(test):
    """Verify charge continuity on a periodic grid with unequal axis lengths."""
    deck = (Path(__file__).resolve().parents[1] / "decks/test/charge-3d").read_text()
    shape = (12, 14, 16)
    dx, dt = 0.25, 0.125
    # The three linear density ramps have integrals 1, 1.25 and 1.5.
    total = -1.0 * 1.25 * 1.5
    for order in ("linear", "quadratic", "cubic", "quartic"):
        with test.subTest(order=order):
            directory = test.directory / order
            directory.mkdir()
            (directory / "os-stdin").write_text(deck.replace('"linear"', f'"{order}"'))
            test.run_case(Path.cwd() / "bin/osiris-3D.e", directory, [],
                          "Osiris run completed normally")
            output = directory / "MS"
            for step in range(5):
                rho = read_grid(output / f"DENSITY/electrons/charge/charge-electrons-{step:06d}.zdf",
                                shape)
                test.assertAlmostEqual(sum(rho) * dx**3, total, delta=2e-6)
                if step:
                    residual = [new - old for new, old in zip(rho, previous)]
                    # The first index varies fastest. Wrap each axis independently.
                    stride = 1
                    for axis, size in enumerate(shape, 1):
                        current = read_grid(output / f"FLD/j{axis}/j{axis}-{step:06d}.zdf", shape)
                        test.assertGreater(max(map(abs, current)), 0.0)
                        for i, value in enumerate(current):
                            left = i - stride
                            if (i // stride) % size == 0:
                                left += size * stride
                            residual[i] += dt / dx * (value - current[left])
                        stride *= size
                    test.assertLessEqual(max(map(abs, residual)), 2e-6, f"step {step}")
                previous = rho
