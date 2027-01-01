"""Read the native, single-process charge-3d checkpoint."""

from math import isfinite
from pathlib import Path
from struct import pack, unpack_from


def _records(data):
    # Native sequential Fortran records have matching four-byte lengths.
    pos = 0
    while pos < len(data):
        if len(data) - pos < 8:
            raise ValueError("Incomplete restart record")
        size = unpack_from("=i", data, pos)[0]
        end = pos + 4 + size
        if size < 0 or end + 4 > len(data) or data[pos:pos+4] != data[end:end+4]:
            raise ValueError(f"Invalid restart record at byte {pos}")
        yield data[pos+4:end]
        pos = end + 4


def particle_state(directory: Path, grid=(12, 14, 16), count=7680) -> bytes:
    """Return x, ix, p and q in particle order for the untagged charge-3d deck."""
    path = directory / "RE" / "rst-000004.n00001"
    records = list(_records(path.read_bytes()))
    marker = b"species rst data - 0x000F"
    if records.count(marker) != 1:
        raise ValueError("Expected one native species record")
    # restart_write_species writes 25 header records, then four arrays.
    # The charge-3d run ends with two simulation records after the arrays.
    species = records[records.index(marker):]
    if len(species) != 31:
        raise ValueError("Unexpected charge-3d checkpoint layout")
    width = len(species[5])
    sizes = [25, 64, 4, 4, 4, width, 12, 24, 24, 4, 8, 4, 4, 8, 4,
             48, 12, 24, 24, 36, 4, 4, 4, width, 4]
    if width not in (4, 8) or list(map(len, species[:25])) != sizes:
        raise ValueError("Invalid species header")
    if (species[1].rstrip() != b"electrons" or species[2] != pack("=i", 1)
            or species[4] != pack("=i", count) or species[11] != bytes(4)
            or species[16] != pack("=3i", *grid)):
        raise ValueError("Expected the untagged charge-3d electron population")
    x, ix, p, q = species[25:29]
    if list(map(len, species[25:])) != [3*count*width, 12*count, 3*count*width,
                                       count*width, 8, 4]:
        raise ValueError("Invalid particle array or trailer size")
    kind = "f" if width == 4 else "d"
    for values in (x, p, q):
        if not all(map(isfinite, memoryview(values).cast(kind))):
            raise ValueError("Nonfinite particle data")
    if any(not 1 <= cell <= grid[i % 3]
           for i, cell in enumerate(memoryview(ix).cast("i"))):
        raise ValueError("Particle cell outside the grid")
    return x + ix + p + q
