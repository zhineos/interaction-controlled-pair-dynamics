# Callisto setup record

The initial transfer failed before replay or propagation because the
frozen import chain also imports two top-level structure helper
modules, `audit_geometry.py` and `validate_structures.py`. Preserve
the initial transfer manifest as the setup-attempt manifest. Add
these two unchanged import dependencies to the final transfer
manifest before the next read-only preflight. Neither helper is
used to source the frozen hopping values in production. No
numerical method, gate, checkpoint, or resource cap was altered.
