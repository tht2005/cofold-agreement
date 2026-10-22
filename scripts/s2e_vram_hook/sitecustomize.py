# Loaded by every Python process started with this directory on PYTHONPATH (s2e_run_queue.sh with VRAM_HOOK=1).
# Inert unless S2_RESERVE_MIB is set; never lets a hook error stop the process it runs in.
import os

if os.environ.get("S2_RESERVE_MIB"):
    try:
        import s2_vram_reserve
        s2_vram_reserve.install()
    except Exception as e:  # noqa: BLE001
        import sys
        sys.stderr.write(f"[s2_vram] hook not installed: {e!r}\n")
