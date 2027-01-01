"""Check cylindrical Yee field locations with a radial field equal to r."""

from charge import read_grid


def check_cylindrical(case, exe, deck):
    for order, radius in (("linear", 4), ("quadratic", 4), ("cubic", 4),
                          ("quartic", 4), ("quadratic", 8)):
        with case.subTest(order=order, radius=radius):
            directory = case.directory / f"{order}-{radius}"
            directory.mkdir()
            data = deck.read_text().replace(
                "num_species = 0,", f'num_species = 0, interpolation = "{order}",'
            )
            data = data.replace("8, 4,", f"8, {radius},")
            dr = radius / 32
            (directory / "os-stdin").write_text(data)
            case.run_case(exe, directory, [], "Osiris run completed normally")

            def field(name):
                path = directory / "MS" / "FLD" / name / f"{name}-000000.zdf"
                return read_grid(path, (32, 32))

            # B1 lies on the axis. The first B2 sample is its reflected neighbor.
            for name, shift in (("e2", 0), ("b2", -0.5)):
                for i, value in enumerate(field(name)):
                    case.assertEqual(value, (i // 32 + shift) * dr)

            # (1/r) d(r*r)/dr = 2, including the limit on axis.
            for name in ("div_e", "div_b"):
                for value in field(name):
                    case.assertAlmostEqual(value, 2.0, places=6)

            # Energy per radian for length 8. Use the exact sums of the
            # midpoint and trapezoidal rules for the radial integrand r**3.
            row = (directory / "HIST" / "fld_ene").read_text().splitlines()[2]
            energy = [float(x) for x in row.split()[2:]]
            uniform = 8 * radius**2 / 4
            radial = 8 * radius**4 / 8
            case.assertEqual(energy, [
                uniform, radial * (1 - 0.5 / 32**2), 0,
                4 * uniform, radial * (1 + 1 / 32**2), 0,
            ])
