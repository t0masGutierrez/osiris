"""Compare 3D current smoothing with periodic binomial averages."""

from charge import read_grid


def binomial(values, stride, size):
    """Apply one [1, 2, 1] / 4 pass along a periodic axis."""
    result = []
    for i, center in enumerate(values):
        position = (i // stride) % size
        left = i - stride if position else i + (size - 1) * stride
        right = i + stride if position + 1 < size else i - (size - 1) * stride
        result.append((values[left] + 2 * center + values[right]) / 4)
    return result


def check_smoothing_3d(test, binary, deck):
    # Compare the first current before changes to the fields can affect motion.
    source = deck.read_text().replace("tmax = 0.5", "tmax = 0.125")
    shape = (12, 14, 16)

    def currents(y, z):
        folder = test.directory / f"y{y}-z{z}"
        folder.mkdir()
        smooth = f"""smooth
{{
  type(2:3) = "{'binomial' if y else 'none'}", "{'binomial' if z else 'none'}",
  order(2:3) = {y}, {z},
}}
"""
        (folder / "os-stdin").write_text(source.replace("diag_current", smooth + "diag_current"))
        test.run_case(binary, folder, [], "Osiris run completed normally")
        return [read_grid(folder / "MS" / "FLD" / j / f"{j}-000001.zdf", shape)
                for j in ("j1", "j2", "j3")]

    raw = currents(0, 0)
    for y, z in ((0, 1), (1, 2), (2, 1), (1, 1), (1, 0)):
        with test.subTest(y=y, z=z):
            for axis, actual in enumerate(currents(y, z)):
                expected = raw[axis]
                for _ in range(y):
                    expected = binomial(expected, shape[0], shape[1])
                for _ in range(z):
                    expected = binomial(expected, shape[0] * shape[1], shape[2])
                for i, (value, ref) in enumerate(zip(actual, expected)):
                    test.assertAlmostEqual(value, ref, delta=2e-6, msg=f"j{axis + 1}, cell {i}")
