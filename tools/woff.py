"""Writes WOFF 1.0 copies of the fonts of the app for the web viewer.

A copy has the same tables as its font, and zlib compresses each table. The web viewer gives the
copies to the browser. The tests of genie-web check that the copies hold the fonts of the app.
Run it from the root of the repository after a change to the fonts of the app:

    python tools/woff.py
"""

import struct
import zlib


def woff(font: bytes) -> bytes:
    flavor, count = struct.unpack(">IH", font[:6])
    records = sorted(
        struct.unpack(">4sIII", font[12 + 16 * index : 28 + 16 * index])
        for index in range(count)
    )
    sfnt_size = 12 + 16 * count + sum((length + 3) & ~3 for _, _, _, length in records)
    start = 44 + 20 * count
    directory = b""
    data = b""
    for tag, checksum, offset, length in records:
        table = font[offset : offset + length]
        packed = zlib.compress(table, 9)
        if len(packed) >= length:
            packed = table
        directory += struct.pack(">4sIIII", tag, start + len(data), len(packed), length, checksum)
        data += packed + b"\0" * (-len(packed) % 4)
    total = 44 + len(directory) + len(data)
    header = struct.pack(
        ">IIIHHIHHIIIII", 0x774F4646, flavor, total, count, 0, sfnt_size, 1, 0, 0, 0, 0, 0, 0
    )
    return header + directory + data


FONTS = ["Inter-Regular", "Inter-SemiBold", "JetBrainsMono-Regular", "JetBrainsMono-Bold"]

if __name__ == "__main__":
    for name in FONTS:
        with open(f"crates/genie/assets/fonts/{name}.ttf", "rb") as file:
            font = file.read()
        with open(f"crates/genie-web/fonts/{name}.woff", "wb") as file:
            file.write(woff(font))
