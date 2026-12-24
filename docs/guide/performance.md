# Performance

On this page we make a calculation faster without changing its result:
one BLAS thread per process, several points of a scan in parallel, and a
GPU for the pure-Python backend. The examples use a spin-1/2 Heisenberg
chain:

```python
import numpy as np
from dmrgpy import spinchain
n = 20
sc = spinchain.Spin_Chain(["S=1/2"]*n)
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
```

## BLAS threads

DMRG makes many small matrix operations, and on small matrices several
BLAS threads are slower than one. It matters most when the machine is
shared, for example on a cluster node or with several runs in parallel,
where a calculation can become 3 to 17 times slower. Pin one thread
before Python imports numpy:

```bash
MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 myscript.py
```

Inside a script, `blasthreads.limit(1)` does the same for one block. It
needs the package `threadpoolctl`, and without it does nothing and gives a
warning:

```python
from dmrgpy import blasthreads
with blasthreads.limit(1):
    e0 = sc.gs_energy()
```

dmrgpy never changes the number of threads by itself.

## Parallel scans

The points of a parameter scan are independent, so they can run in
parallel processes. `parallel.pcall(f, args)` applies `f` to every entry
of `args` and returns the list of results, in order. Here the scan is the
ground-state energy of the chain in a field $b$ along $z$:

```python
from dmrgpy import parallel
parallel.cores = 4                 # processes; 1 runs in serial

def energy(b):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1)) + b*sum(sc.Sz)
    sc.set_hamiltonian(h)
    return sc.gs_energy()

bs = np.linspace(0., 1., 8)        # the fields of the scan
es = parallel.pcall(energy, bs)    # one process per point
```

`f` builds its own chain, since a chain holds the state of one solve and
is not shared between processes. It can return the chain and its states
too. A returned chain solves its ground state again when it is read, and a
returned state is kept as it is. Pin one BLAS thread per process as
above, or the processes compete for the cores. `parallel.cores` is 1 by
default, and the processes need the package `multiprocess`; without it
`pcall` runs in serial. See `examples/utilities/parallel`.

## GPU

The `itensor_version="python"` backend can keep its tensors on a GPU. It
needs `jax` with CUDA support and a GPU with fast double precision, as
in data-centre cards. A consumer card with slow double precision does not
give a speedup here, but it does for a KPM correlator, see below. The
switch is global and is set before building a chain:

```python
from dmrgpy.pyitensor import backend
backend.set_backend("jax")       # "numpy", the default, goes back to the CPU
print(backend.device_info())     # for example "jax: cuda:0"
sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
sc.set_hamiltonian(h)
```

The chain is then built as before, on this backend. The rest of the
script does not change, and the results agree with the CPU ones to about
$10^{-11}$. A GPU is slower than the CPU below a bond dimension of about
120. At 240 it is about 5 to 11 times faster, with the tensor shapes
fixed by `backend.set_pad_bonds(sc.maxm)`, which compiles each kernel
only once. So it pays for real-time evolution, where the bond dimension
grows, and rarely for a 1D ground state. The measurements are in
`docs/gpu_cpu_performance.md`.

For a dynamical correlator with KPM it is better to move only the
Chebyshev recursion to the GPU and to keep the ground state on the CPU:

```python
from dmrgpy.pyitensor import backend
backend.set_kpm_backend("jax")          # None, the default, goes back to the CPU
backend.set_kpm_precision("single")     # only for a card with slow double precision
```

The calls of the script do not change. The recursion runs in double
precision by default, which is the right choice on a data-centre card, and
then the curve is as accurate as the CPU one. In single precision the
curve has an error of a few $10^{-4}$ of its peak, which a larger
`kpmmaxm` does not reduce. For a 30-site chain, a V100 runs the
recursion in about 30 s at `kpmmaxm=128` and 40 s at 256, where one CPU
core takes about 2 and 8 minutes. A consumer card (RTX A2000) takes about
65 s in double precision at 128 and 27 s in single precision, and 76 s in
single precision at 256. The first correlator of a script
also compiles the kernels. `backend.set_compile_cache(folder)` keeps them
on disk, so that the next script does not compile them again.

The `itensor_version="julia_live"` backend has its own switch for the same
recursion. It needs the Julia package CUDA.jl in the Julia environment of
`juliacall`, and it is set before the first chain is built:

```python
from dmrgpy.mpsjulialive import device
device.set_backend("cuda")       # "cpu", the default, goes back to the CPU
print(device.device_info())      # for example "julia_live: cuda, Tesla V100-SXM2-16GB"
```

The ground state stays on the CPU here too, and
`device.set_precision("single")` is the switch for single precision.
A V100 gives about the same times as for `"python"` above. On the
consumer card the recursion is about 1.6 times faster than `julia_live` on
one CPU core in double precision at `kpmmaxm=128`, and about 4 times
faster in single precision.
In a conserved sector the recursion stays on the CPU, with a warning,
since there the CPU is 7 to 11 times faster. The switch turns on the
signal handling of Julia, which the GPU needs, so in that script Ctrl-C
no longer raises `KeyboardInterrupt`.

Exact diagonalization has its own switch. It moves the sparse ED routes
to the GPU: the Krylov solve of the ground and excited states, the KPM
moments of a dynamical correlator, and real-time evolution. These are
products of a sparse matrix with a vector, so they are limited by memory
bandwidth and not by double-precision arithmetic, and a consumer card
also gives a speedup. The switch is separate from the one above, so ED
can run on the GPU while the MPS backend stays on the CPU:

```python
from dmrgpy.edtk import device
device.set_backend("jax")        # "numpy", the default, goes back to the CPU
```

The results agree with the CPU ones to rounding. Small matrices, the
full diagonalization, imaginary-time evolution and building the
Hamiltonian stay on the CPU.

The leading-log flow of the STM spectrum
([Leading logs](kondo.md#leading-logs)) runs on the GPU, with the same
numbers, under the first switch, `backend.set_backend("jax")`. Its memory
grows as the square of the number of states of the impurity, so a large
impurity needs a card with much memory and full double precision.
