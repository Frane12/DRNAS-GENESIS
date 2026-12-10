"""Atomic checkpoints and a nonblocking, per-task worker lock for NS searches."""
from contextlib import contextmanager
import fcntl
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

from .runtime import digest


@contextmanager
def worker(out, task, family):
    location = out / family / digest(task)
    location.mkdir(parents=True, exist_ok=True)
    with (location / "lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            yield None
        else:
            yield location / "checkpoint.json"


def save(path, state):
    with NamedTemporaryFile("w", dir=path.parent, delete=False) as stream:
        try:
            json.dump(state, stream, ensure_ascii=False, allow_nan=False)
            stream.flush()
            os.fsync(stream.fileno())
        except BaseException:
            Path(stream.name).unlink(missing_ok=True)
            raise
    os.replace(stream.name, path)
