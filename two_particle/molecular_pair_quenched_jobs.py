"""Common synthetic/physical one-leg job engine. Does not open model or launch files."""

from dataclasses import dataclass
from fractions import Fraction as Q
import re
import time

import numpy as np

from two_particle import molecular_pair_quenched_checkpoint as ck
from two_particle import molecular_pair_quenched_endpoint as k
from two_particle import verify_molecular_pair_quenched_endpoint as reducer


ZERO = (Q(0), Q(0), Q(0))


def tokens(qs):
    return [str(x) for x in qs]


@dataclass(frozen=True)
class Job:
    arm: str
    fiber: int
    scope: str
    binding: str
    side: int
    hops: tuple
    tau: tuple
    node: tuple
    densities: dict
    slabs: int
    slab_steps: int = 64

    def __post_init__(self):
        if (self.arm not in reducer.ARMS or self.fiber not in range(4)
                or set(self.densities) != set(reducer.ARMS)
                or not re.fullmatch(r"[a-f0-9]{64}", self.binding)
                or self.slab_steps <= 0 or self.slab_steps % 4 or self.slabs <= 0
                or self.scope not in ("synthetic", "registered-physical")
                or self.scope == "registered-physical"
                and (self.side, len(self.tau), self.slabs, self.slab_steps) != (64, 4, 16, 64)):
            raise ValueError("Invalid job design.")

    @property
    def shape(self):
        return (self.slab_steps, self.side**2, len(self.tau), len(self.tau))

    @property
    def grid(self):
        return np.indices((self.side, self.side)).reshape(2, -1).T

    def initial(self):
        return k.C.pt(np.broadcast_to(np.eye(len(self.tau)), self.shape[1:]))

    def identity(self, index, predecessor):
        return {"scope": self.scope, "binding": self.binding, "arm": self.arm, "fiber": self.fiber,
                "slab": index, "first_microstep": index*self.slab_steps, "steps": self.slab_steps,
                "predecessor": predecessor}


def expired(deadline_ns):
    if deadline_ns is not None and time.time_ns() >= deadline_ns:
        raise TimeoutError("Fixed endpoint budget expired.")


def score(job, grid, step, state, total):
    err = sum(total)
    if not 0 <= err <= reducer.PROP_CAP:
        raise ValueError(f"One-leg error cap exceeded at microstep {step}.")
    # Score the right endpoint at its own time, not the preceding polynomial's constant.
    (gen,), _ = k.hopping_polynomial(job.hops, job.tau, job.node, grid, job.side,
                                     step*k.STEP, degree=0)
    # One operator and one propagator for both launch densities in this receiver/fiber.
    op = k.energy_operator(gen, state)
    return [step//4, {b: {"contraction_eV": tokens(k.contraction(op, job.densities[b])),
                           "shared_propagator_error": str(err)} for b in reducer.ARMS}]


def portable_matmul(x, y):
    """Stacked complex matrix product with explicit elementwise products in a fixed order.

    No BLAS: numpy's `@` on stacked complex matrices calls the platform BLAS (Accelerate,
    OpenBLAS, ...), whose rounding and summation order differ between machines, so candidates
    and hence stored endpoints were not reproducible across platforms (4 Dec 2026).
    """
    xr, xi, yr, yi = x.real, x.imag, y.real, y.imag
    zr = xr[..., :, 0, None]*yr[..., None, 0, :] - xi[..., :, 0, None]*yi[..., None, 0, :]
    zi = xr[..., :, 0, None]*yi[..., None, 0, :] + xi[..., :, 0, None]*yr[..., None, 0, :]
    for m in range(1, x.shape[-1]):
        zr = zr + (xr[..., :, m, None]*yr[..., None, m, :] - xi[..., :, m, None]*yi[..., None, m, :])
        zi = zi + (xr[..., :, m, None]*yi[..., None, m, :] + xi[..., :, m, None]*yr[..., None, m, :])
    z = np.empty(zr.shape, dtype=np.complex128)
    z.real, z.imag = zr, zi
    return z


def portable_candidate_piece(generator, left, step=k.STEP):
    """Untrusted Taylor candidates, term for term as defect.candidate but without BLAS.

    Candidates carry no trust: every piece is still validated by the sealed interval replay
    (k.replay_piece). Only the reproducibility of the stored bits changes.
    """
    b = [coef.center() for coef in k.defect.rhs_coefficients(generator, step)]
    out = [left.center()]
    for n in range(k.STATE_DEGREE):
        out.append(sum(portable_matmul(b[j], out[n-j]) for j in range(min(n+1, len(b))))/(n+1))
    z = [k.C.pt(a) for a in out]
    return z, k.C.pt(k.defect.sum_intervals(z).center())


def evolve_slab(job, index, predecessor, state, total, deadline_ns=None):
    grid = job.grid
    first = index*job.slab_steps
    header = job.identity(index, predecessor)
    header["cumulative_start"] = tokens(total)
    points = np.empty(job.shape, dtype=ck.POINT)
    local, scores = [], [score(job, grid, 0, state, total)] if first == 0 else []
    for r in range(job.slab_steps):
        expired(deadline_ns)
        n = first+r
        h, tail = k.hopping_polynomial(job.hops, job.tau, job.node, grid, job.side, n*k.STEP)
        coeff, right = portable_candidate_piece(h, state)
        err = k.replay_piece(h, tail, state, coeff, right)
        local.append(tokens(err))
        total = tuple(a+b for a,b in zip(total,err,strict=True))
        points[r] = ck.point(right)
        if (n+1)%4 == 0:
            scores.append(score(job, grid, n+1, right, total))
        state = right
    expired(deadline_ns)
    header.update(local=local, cumulative_end=tokens(total), scores=scores)
    return header, points, state, total


def scan(job, directory, *, semantic, complete=False, deadline_ns=None):
    """Recover a contiguous prefix; semantic replay recomputes every bit and score."""
    names = sorted(directory.glob("slab-*.bin"))
    if (len(names) > job.slabs or [p.name for p in names] != [f"slab-{i:02d}.bin" for i in range(len(names))]
            or complete and len(names) != job.slabs):
        raise ValueError("Incomplete or noncontiguous sealed slab chain.")
    pred, state, total, rows = job.binding, job.initial(), ZERO, {}
    for index, path in enumerate(names):
        expired(deadline_ns)
        h, points, file_digest = ck.read_slab(path,job.shape)
        expected = job.identity(index,pred)
        if any(h.get(key) != value for key,value in expected.items()) or h.get("cumulative_start") != tokens(total):
            raise ValueError("Checkpoint binding, predecessor, or carried allowance mismatch.")
        if semantic:
            reference, data, state, total = evolve_slab(job,index,pred,state,total,deadline_ns)
            if ck.canonical(reference) != ck.canonical(h) or memoryview(points).cast("B") != memoryview(data).cast("B"):
                raise ValueError("Semantic checkpoint replay mismatch.")
        else:
            # Fast structural recovery is for synthetic measurement only.
            if job.scope != "synthetic":
                raise ValueError("Physical recovery requires semantic replay.")
            if len(h["local"]) != job.slab_steps:
                raise ValueError("Missing local allowances.")
            for local in h["local"]:
                v = tuple(map(Q,local))
                if len(v) != 3 or min(v) < 0:
                    raise ValueError("Invalid local allowance.")
                total = tuple(a+b for a,b in zip(total,v,strict=True))
            if tokens(total) != h["cumulative_end"]:
                raise ValueError("Checkpoint cumulative allowance mismatch.")
            state = k.C.pt(points[-1])
        first = index*job.slab_steps//4
        last = first+job.slab_steps//4
        if [row[0] for row in h["scores"]] != list(range(first if index==0 else first+1,last+1)):
            raise ValueError("Invalid slab score grid.")
        for j, sources in h["scores"]:
            if set(sources) != set(reducer.ARMS):
                raise ValueError("Invalid source rows.")
            for b, value in sources.items():
                rows[job.arm,b,job.fiber,j] = value
        pred = file_digest
    expired(deadline_ns)
    return len(names),pred,state,total,rows


def produce(job, directory, deadline_ns=None):
    """Resume only from a semantically replayed prefix; write each slab once."""
    t0 = time.perf_counter()
    n,pred,state,total,_ = scan(job,directory,semantic=True,deadline_ns=deadline_ns)
    recover = time.perf_counter()-t0
    writing = compute = 0.
    byte_count = 0
    for i in range(n,job.slabs):
        t0 = time.perf_counter()
        header,points,state,total = evolve_slab(job,i,pred,state,total,deadline_ns)
        compute += time.perf_counter()-t0
        expired(deadline_ns)
        path = directory/f"slab-{i:02d}.bin"
        t0 = time.perf_counter()
        pred = ck.write_slab(path,header,points)
        writing += time.perf_counter()-t0
        byte_count += path.stat().st_size
        expired(deadline_ns)
    return {"recovered_slabs": n, "prefix_replay_s": recover, "compute_s": compute, "write_s": writing,
            "bytes_written": byte_count, "last_digest": pred, "cumulative_allowances": tokens(total)}


def reduce_verified(jobs, directory, launch, row_norm, length, *, samples, deadline_ns=None):
    """No packet result until all eight jobs have passed semantic replay."""
    if [(j.arm,j.fiber) for j in jobs] != [(a,i) for a in reducer.ARMS for i in range(4)]:
        raise ValueError("Exactly eight canonical jobs are required for packet reduction.")
    rows = {}
    for j in jobs:
        *_, block = scan(j,directory/f"{j.arm}-{j.fiber}",semantic=True,complete=True,deadline_ns=deadline_ns)
        rows.update(block)
    result = reducer.packet_reduction(rows,launch,row_norm,length=length,samples=samples)
    expired(deadline_ns)
    return result
