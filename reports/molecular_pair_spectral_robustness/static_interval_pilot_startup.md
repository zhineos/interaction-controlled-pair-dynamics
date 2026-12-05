# Static interval pilot startup correction

The first pinned entry point stopped in `fourier` with
`ValueError: assignment destination is read-only` when filling the
first Bloch block. NumPy returns a read-only zero-valued imaginary
view of a real array. No inertia, interval or state was scored.
The only correction is to copy each lower endpoint on interval
construction as well as its upper endpoint. The pre-correction
runner SHA-256 was
`0877f5e0195c05da5771ce20165d520d66d3b41abcb65f84d9fd8041bb47d57c`.
No frame, bracket, tolerance or stopping condition was changed.
