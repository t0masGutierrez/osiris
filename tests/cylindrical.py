"""Check cylindrical Yee field locations with a radial field equal to r."""

from charge import read_grid


def check_cylindrical(case, exe, deck):
    for order in ("linear", "quadratic", "cubic", "quartic"):
        with case.subTest(order=order):
            directory = case.directory / order
            directory.mkdir()
            data = deck.read_text().replace(
                "num_species = 0,", f'num_species = 0, interpolation = "{order}",'
            )
            (directory / "os-stdin").write_text(data)
            case.run_case(exe, directory, [], "Osiris run completed normally")

            def field(name):
                path = directory / "MS" / "FLD" / name / f"{name}-000000.zdf"
                return read_grid(path, (32, 32))

            # B1 lies on the axis. The first B2 sample is its reflected neighbor.
            for name, shift in (("e2", 0), ("b2", -0.5)):
                for i, value in enumerate(field(name)):
                    case.assertEqual(value, (i // 32 + shift) / 8)

            # (1/r) d(r*r)/dr = 2, including the limit on axis.
            for name in ("div_e", "div_b"):
                for value in field(name):
                    case.assertAlmostEqual(value, 2.0, places=6)
