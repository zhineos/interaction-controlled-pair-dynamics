"""Canonical point-form endpoint slabs, with digest chaining and atomic publication."""

import hashlib
import json
import os
from pathlib import Path
import stat
import struct
import tempfile

import numpy as np


MAGIC = b"MPQE\x01"
POINT = np.dtype("<c16")
MAX_HEADER = 1 << 20


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("ascii")


def digest(value):
    return hashlib.sha256(canonical(value)).hexdigest()


def fsync_dir(path):
    fd = os.open(path, os.O_RDONLY | os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def atomic_publish(path, *blocks, mode=0o600):
    """Durably publish without replacing an earlier result, even on a race."""
    path = Path(path)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.",
                                     suffix=".partial", delete=False) as out:
        temp = Path(out.name)
        try:
            os.fchmod(out.fileno(), mode)
            for block in blocks:
                out.write(block)
            out.flush()
            os.fsync(out.fileno())
            os.link(temp, path)
        finally:
            temp.unlink(missing_ok=True)
    fsync_dir(path.parent)


def publish_json(path, value):
    atomic_publish(path, canonical(value), b"\n")


def point(state):
    """Extract a dyadic point's actual bits, not an arithmetic midpoint."""
    if not (np.array_equal(state.r.l, state.r.u) and np.array_equal(state.i.l, state.i.u)):
        raise ValueError("Checkpoint state is not a point.")
    z = np.empty(state.r.l.shape, dtype=POINT)
    z.real, z.imag = state.r.l, state.i.l
    if not np.isfinite(z).all():
        raise ValueError("Nonfinite point.")
    return z


def write_slab(path, header, points):
    if points.dtype != POINT or not points.flags.c_contiguous or not np.isfinite(points).all():
        raise ValueError("Invalid point-form payload.")
    meta = canonical(header)
    if not 0 < len(meta) <= MAX_HEADER:
        raise ValueError("Oversized slab header.")
    lead = MAGIC + struct.pack("<Q", len(meta))
    data = memoryview(points).cast("B")
    h = hashlib.sha256(lead + meta)
    h.update(data)
    tail = h.digest()
    atomic_publish(path, lead, meta, data, tail)
    return tail.hex()


def read_slab(path, shape):
    """Only final names are read. Check size, canonical metadata and all bytes."""
    path = Path(path)
    if not stat.S_ISREG(path.lstat().st_mode):
        raise ValueError(f"Not a regular checkpoint: {path.name}")
    nbytes = int(np.prod(shape)) * POINT.itemsize
    with path.open("rb") as f:
        lead = f.read(len(MAGIC) + 8)
        if len(lead) != len(MAGIC) + 8 or not lead.startswith(MAGIC):
            raise ValueError(f"Invalid slab format: {path.name}")
        size = struct.unpack("<Q", lead[len(MAGIC):])[0]
        if not 0 < size <= MAX_HEADER or os.fstat(f.fileno()).st_size != len(lead)+size+nbytes+32:
            raise ValueError(f"Invalid slab length: {path.name}")
        meta, data, tail = f.read(size), f.read(nbytes), f.read(32)
    h = hashlib.sha256(lead + meta)
    h.update(data)
    if h.digest() != tail:
        raise ValueError(f"Slab digest mismatch: {path.name}")
    header = json.loads(meta)
    if not isinstance(header, dict) or canonical(header) != meta:
        raise ValueError(f"Noncanonical metadata: {path.name}")
    points = np.frombuffer(data, dtype=POINT).reshape(shape)
    if not np.isfinite(points).all():
        raise ValueError(f"Nonfinite slab payload: {path.name}")
    return header, points, tail.hex()
