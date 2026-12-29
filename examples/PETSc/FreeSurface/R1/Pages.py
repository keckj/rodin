# Distributed under the Boost Software License, Version 1.0.
"""Render the published plots for manual reading on a headless compute node."""
import sys
import zipfile
import struct
import zlib
from pathlib import Path
import numpy as np

with zipfile.ZipFile("pdfium.whl") as wheel:
    wheel.extractall("pdfium")
sys.path.insert(0, "pdfium")
import pypdfium2 as pdfium


def chunk(tag, data):
    return struct.pack(">I", len(data)) + tag + data + struct.pack(">I",zlib.crc32(tag+data))


pdf = pdfium.PdfDocument("r1-ref/Miloh1.pdf")
for i in [4,9,10,11,12,13]:
    page = pdf[i-1]
    bitmap = page.render(scale=1450/page.get_height(), grayscale=True)
    pixels = bitmap.to_numpy().reshape(bitmap.height,bitmap.width)
    data = b"".join(b"\0"+row.tobytes() for row in pixels)
    payload = struct.pack(">IIBBBBB",bitmap.width,bitmap.height,8,0,0,0,0)
    Path(f"out/page{i}.png").write_bytes(b"\x89PNG\r\n\x1a\n"+chunk(b"IHDR",payload)
        +chunk(b"IDAT",zlib.compress(data))+chunk(b"IEND",b""))
