"""Opt-in, lossless active Fourier states for sampled T3 record intervals."""
import hashlib
import json
import math
from pathlib import Path
import shutil

import numpy as np


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


class ModalOutput:
    def __init__(self, path, n, steps, dt, start, stop, max_mib, provenance):
        if not (0 <= start < stop <= steps and n >= 12 and n % 2 == 0
                and math.isfinite(dt) and dt > 0 and max_mib > 0):
            raise ValueError('invalid modal interval/grid/budget')
        self.path = Path(path)
        self.n, self.dt, self.start, self.stop = n, dt, start, stop
        self.provenance = provenance
        self.count = (2 * ((n - 1) // 3) + 1) ** 3
        self.bytes_bound = (stop - start + 1) * (48 * self.count + 2048) + 8 * self.count + 8192
        if self.bytes_bound > max_mib * 1024**2:
            raise ValueError('modal storage budget exceeded before execution')
        self.states, self.indices, self.mask = [], None, None

    def observe(self, step, t, ah, mask):
        if not self.start <= step <= self.stop:
            return
        if step != self.start + len(self.states) or not math.isclose(t, step*self.dt, rel_tol=0, abs_tol=1e-10):
            raise ValueError('noncontiguous modal interval or inconsistent time')
        if (ah.shape != (3, self.n, self.n, self.n) or ah.dtype != np.complex128
                or mask.shape != ah.shape[1:] or mask.dtype != np.bool_
                or not np.isfinite(ah).all() or np.any(ah[:, ~mask] != 0)):
            raise ValueError('invalid modal array or nonzero omitted mode')
        if self.indices is None:
            freq = np.rint(np.fft.fftfreq(self.n, 1/self.n))
            keep = abs(freq) < self.n/3
            expected = keep[:, None, None] & keep[None, :, None] & keep[None, None, :]
            if not np.array_equal(mask, expected) or int(mask.sum()) != self.count:
                raise ValueError('unexpected Fourier mask')
            if shutil.disk_usage(self.path.parent).free < self.bytes_bound:
                raise ValueError('insufficient disk space for modal interval')
            self.path.mkdir(exist_ok=False)
            self.mask = mask.copy()
            self.indices = np.flatnonzero(mask).astype('<i8')
            np.save(self.path/'indices.npy', self.indices, allow_pickle=False)
        elif not np.array_equal(mask, self.mask):
            raise ValueError('Fourier mask changed')
        filename = f'step_{step:06d}.npy'
        file = self.path/filename
        np.save(file, ah.reshape(3, -1)[:, self.indices], allow_pickle=False)
        self.states.append(dict(step=step, t=float(t), file=filename, sha256=digest(file)))

    def finish(self):
        if len(self.states) != self.stop - self.start + 1:
            raise ValueError('incomplete modal interval; no completion manifest')
        manifest = dict(schema='DRNAS_MODAL_INTERVAL_1', scope='RESEARCH_ONLY_SAMPLED_T3',
                        continuous_certificate=False, n=self.n, dt=self.dt,
                        start=self.start, stop=self.stop, shape=[3, self.n, self.n, self.n],
                        domain='[0,2pi)^3', fft_norm='forward', fft_axes=[-3,-2,-1],
                        mask='max_abs_integer_k<n/3', packing='C-order flat spatial indices',
                        omitted_values='zero', indices_file='indices.npy',
                        indices_sha256=digest(self.path/'indices.npy'), dtype='complex128',
                        payload_bytes_bound=self.bytes_bound, provenance=self.provenance,
                        states=self.states, initial_error_certified=False)
        tmp = self.path/'manifest.tmp'
        tmp.write_text(json.dumps(manifest, indent=2, allow_nan=False)+'\n')
        tmp.replace(self.path/'manifest.json')
        return manifest
