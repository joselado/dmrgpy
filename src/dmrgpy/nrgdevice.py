"""The device of the forward pass of the NRG of nrgspectral (phase 1 of
section 8 of docs/new_methods/impurity_cluster_nrg/mps_gpu_plan.md).

What moves to the device: the eigh of the blocks of a shell, and the
stacked products of _carry and _site_f, which were 79% of the time of a
twist on the host. The eigenvectors of a shell stay on the device for
those products, and come back to the host as well, since the trim, the
backward pass and the Lehmann sum read them there; the operator blocks
come back to the host. The control flow, the energies, the truncation and
the lean store stay on the host.

The library is PyTorch (the author's pick of 2026-12-11), an optional
import: JAX compiles every operation once per array shape, also eagerly,
and the blocks of the NRG change shape at every shell (0.15 s for the
first eigh at a new size on a V100, against 0.01 s of work; the gate of
the plan). Everything is float64.

device= of nrgspectral.spectral_poles and iterate:

- None: the host (numpy), unchanged.
- "torch": the first CUDA device. Without PyTorch or without CUDA it
  falls back to the host with a RuntimeWarning that says so.
- "torch:cpu": the same code path on the CPU, for tests of the device
  route where there is no card; it is not faster than the host.

A block below DEVICE_MIN states is diagonalized on the host, and a product
below FLOP_MIN multiply-adds stays on the host, where the launch of a
kernel costs more than the work."""

import warnings

import numpy as np

DEVICE_MIN = 200 # a block below this many states is diagonalized on the host
FLOP_MIN = 4e6 # a product below this many multiply-adds stays on the host
DEVICES = (None, "torch", "torch:cpu")


class TorchDevice(object):
    """eigh and stacked products on one PyTorch device, in float64."""

    def __init__(self, where):
        import torch
        self.torch = torch
        self.dev = torch.device(where)
        self.name = "torch:" + str(self.dev)

    def put(self, a):
        return self.torch.from_numpy(np.ascontiguousarray(a)).to(self.dev)

    def get(self, a):
        return a.cpu().numpy()

    def eigh(self, H):
        """(e, U, Ud): the eigenvalues and eigenvectors on the host, and
        the eigenvectors on the device."""
        if H.shape[0] < DEVICE_MIN:
            e, U = np.linalg.eigh(H)
            return e, U, self.put(U)
        e, Ud = self.torch.linalg.eigh(self.put(H))
        return self.get(e), self.get(Ud), Ud

    def stacked(self, left, right):
        """sum_i L_i^T R_i for lists of device arrays with equal widths:
        one product of the stacked pieces, back on the host."""
        L = left[0] if len(left) == 1 else self.torch.cat(left, 0)
        R = right[0] if len(right) == 1 else self.torch.cat(right, 0)
        return self.get(L.T @ R)


def get_device(device):
    """The device object of device= (module docstring), or None for the
    host. "torch" without PyTorch or CUDA warns and returns None."""
    if device is None:
        return None
    if isinstance(device, TorchDevice):
        return device
    if device not in DEVICES:
        raise ValueError("device must be one of %s, got %r" % (DEVICES,
                                                               device))
    try:
        import torch
    except ImportError:
        torch = None
    if device == "torch:cpu":
        if torch is None:
            raise ImportError("device=\"torch:cpu\" needs PyTorch")
        return TorchDevice("cpu")
    if torch is None or not torch.cuda.is_available():
        warnings.warn("nrgspectral: device=\"torch\" needs PyTorch with a "
                      "CUDA device, %s; the forward pass runs on the host"
                      % ("PyTorch is not installed" if torch is None
                         else "and torch.cuda.is_available() is False"),
                      RuntimeWarning, stacklevel=3)
        return None
    return TorchDevice("cuda")
