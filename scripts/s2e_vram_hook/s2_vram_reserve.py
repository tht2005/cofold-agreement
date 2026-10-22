"""Hold a target's GPU memory for the whole of each model run, so other users' jobs cannot take it mid-run.

On a shared multi-GPU server, other jobs grew by 20+ GB on a card minutes after we claimed it, and our runs then ran out of
memory. PyTorch's caching allocator keeps freed memory reserved for the process, so one allocation of
S2_RESERVE_MIB, freed at once, holds that memory for the process, and the model's tensors are carved out of it.
torch.cuda.empty_cache is a no-op while the reservation is held (Boltz-2 and Chai-1 call it mid-run). Where the
memory sits does not change any result.

If the memory is not free when a model starts (other jobs grew during the MSA step or between models), the process
waits and retries instead of starting and crashing, for up to S2_RESERVE_WAIT_S (default 3600 s); after that it
runs without a reservation, as before.

Roles, from the command line of the process:
  boltz     `boltz predict ...`: reserves at start-up, holds until exit.
  protenix  `.../protenix/runner/inference.py ...`: the same.
  thalkak   Thal-Kak's own process runs Chai-1 in-process (Structure.script.chai.run_chai.main): reserves around
            that call only and releases after it, so Thal-Kak does not hold memory while Protenix runs.
Any other process (colabfold_batch, chai-lab a3m-to-pqt, validate.py, DataLoader workers) is left alone.

Each model run appends `time,tag,model,reserve_mib,waited_s,reserved,peak_alloc_mib,peak_reserved_mib,status`
to S2_VRAM_LOG, so the reservation can later be sized from measured peaks.
"""
import atexit
import os
import sys
import time

PREFIX = "[s2_vram]"
SMALL_MIB = 256  # also fill the allocator's small-block pool (blocks <= 1 MiB live in their own 2 MiB segments)


def _log(msg):
    sys.stderr.write(f"{PREFIX} {msg}\n")
    sys.stderr.flush()


def _role():
    argv0 = os.path.basename(sys.argv[0]) if sys.argv and sys.argv[0] else ""
    if argv0 == "boltz" and "predict" in sys.argv[1:2]:
        return "boltz"
    if sys.argv and sys.argv[0].endswith(os.path.join("runner", "inference.py")) and "protenix" in sys.argv[0]:
        return "protenix"
    if argv0 == "thalkak":
        return "thalkak"
    return None


class Reservation:
    def __init__(self, model):
        self.model = model
        self.mib = int(os.environ["S2_RESERVE_MIB"])
        self.waited = 0.0
        self.held = False
        self.real_empty_cache = None

    def take(self):
        try:
            self._take()
        except Exception as e:  # noqa: BLE001 -- the model must still run if the hook fails
            _log(f"{self.model}: reservation failed ({e!r}); running without one")

    def _take(self):
        import torch
        wait_max = float(os.environ.get("S2_RESERVE_WAIT_S", "3600"))
        t0, last_note = time.time(), 0.0
        while True:
            try:
                free0 = torch.cuda.mem_get_info()[0] // 2**20
                big = torch.empty(self.mib * 2**20, dtype=torch.uint8, device="cuda")
                small = [torch.empty(2**20, dtype=torch.uint8, device="cuda") for _ in range(SMALL_MIB)]
                del big, small
                self.held = True
                break
            except torch.cuda.OutOfMemoryError:
                big = small = None
                torch.cuda.empty_cache()
                now = time.time()
                if now - t0 > wait_max:
                    _log(f"{self.model}: {self.mib} MiB not free after {now - t0:.0f} s; running without a reservation")
                    break
                if now - last_note >= 300:
                    _log(f"{self.model}: waiting for {self.mib} MiB (free {torch.cuda.mem_get_info()[0] // 2**20} MiB)")
                    last_note = now
                time.sleep(30)
        self.waited = time.time() - t0
        if self.held:
            self.real_empty_cache = torch.cuda.empty_cache
            torch.cuda.empty_cache = _noop
            torch.cuda.memory.empty_cache = _noop
            _log(f"{self.model}: reserved {self.mib} + {SMALL_MIB} MiB after {self.waited:.0f} s "
                 f"(free before {free0} MiB)")
        torch.cuda.reset_peak_memory_stats()

    def release(self, status):
        try:
            self._release(status)
        except Exception as e:  # noqa: BLE001
            _log(f"{self.model}: release failed ({e!r})")

    def _release(self, status):
        import torch
        peak_a = torch.cuda.max_memory_allocated() // 2**20
        peak_r = torch.cuda.max_memory_reserved() // 2**20
        held = f"of {self.mib} held" if self.held else "with no reservation"
        _log(f"{self.model}: peak allocated {peak_a} MiB, peak reserved {peak_r} MiB {held} ({status})")
        if self.real_empty_cache is not None:
            torch.cuda.empty_cache = self.real_empty_cache
            torch.cuda.memory.empty_cache = self.real_empty_cache
            self.real_empty_cache()
            self.real_empty_cache = None
        path = os.environ.get("S2_VRAM_LOG")
        if path:
            with open(path, "a") as fh:
                fh.write(",".join(map(str, (time.strftime("%Y-%m-%dT%H:%M:%S%z"), os.environ.get("S2_VRAM_TAG", ""),
                                            self.model, self.mib, f"{self.waited:.0f}", int(self.held), peak_a, peak_r,
                                            status))) + "\n")


def _noop(*_a, **_k):
    return None


def _hold_for_process(model):
    res = Reservation(model)
    res.take()
    atexit.register(lambda: res.release("exit"))


def _wrap_chai(main):
    def wrapped(*args, **kwargs):
        res = Reservation("chai1")
        res.take()
        status = "error"
        try:
            out = main(*args, **kwargs)
            status = "ok"
            return out
        finally:
            res.release(status)
    return wrapped


def _patch_on_import(modname, attr, wrap):
    """Replace modname.attr with wrap(modname.attr) as soon as the module is first imported."""
    import importlib.abc
    import importlib.util

    class Finder(importlib.abc.MetaPathFinder):
        def find_spec(self, name, path=None, target=None):
            if name != modname:
                return None
            sys.meta_path.remove(self)
            try:
                spec = importlib.util.find_spec(name)
            finally:
                sys.meta_path.insert(0, self)
            if spec is None or spec.loader is None:
                return spec
            exec_module = spec.loader.exec_module

            def exec_and_wrap(module):
                exec_module(module)
                setattr(module, attr, wrap(getattr(module, attr)))
                _log(f"wrapped {modname}.{attr}")
            spec.loader.exec_module = exec_and_wrap
            return spec

    sys.meta_path.insert(0, Finder())


def install():
    role = _role()
    if role in ("boltz", "protenix"):
        _hold_for_process({"boltz": "boltz2", "protenix": "protenix_v1"}[role])
    elif role == "thalkak":
        _patch_on_import("Structure.script.chai.run_chai", "main", _wrap_chai)
