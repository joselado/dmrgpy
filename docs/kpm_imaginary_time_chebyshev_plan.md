# Plan: a Chebyshev expansion in the imaginary-time propagator for dynamical correlators

In the following we see whether a Chebyshev expansion in
$y=e^{-\tau(H-E_0)}$ can replace the energy-filtered KPM
(`kpm_energy_truncate`), and whether it gives dynamical correlators that
are stable at modest bond dimension (`maxm` 16 to 64) on chains with
couplings beyond the first neighbor. The note gives the problem with its
numbers, what others have done, the method with the derivations that were
checked, the reconstruction, the cost, the measurements, the
certificates, the backends, the tests, the order of the work, a verdict,
and the decisions that are left to the author. No code in `src/` or
`tests/` was written. The measurements were made with scratch scripts,
with exact vectors first and then on `itensor_version="python"`.

The outcome in short. The expansion works: it needs no window and no
projection, with a small margin its moments stay bounded, it has the
doubling check, and it returns the Lorentzian of half width `delta` of
the other submodes. It does not reach the second goal, and it is not
worth building. Its vectors are truncated as hard as the ones of plain
KPM. Once plain KPM is reconstructed with the same Lorentzian line,
which `kernel="hodc"` with `hodc_order=1` already does, the two have
about the same error at the same `maxm` of 16 and 32, and plain KPM is 3
to 15 times faster. At
the same `maxm` the split evolution of `submode="TD"` is 2 to 7 times
more accurate than both wherever the error is above a few times 1e-3.
The idea is also not new: Ganahl and coworkers proposed and tried it.

## The problem, with numbers

All curves below are $\langle S^z_c\,\delta(\omega-H+E_0)\,S^z_c\rangle$
of a middle site at `delta=0.1`, on 400 frequencies from 0.02 to 4. The
error of a curve is its largest difference to the exact curve with the
same line shape, relative to the peak of that exact curve. For a
Chebyshev route the exact curve is the same reconstruction of the exact
moments. In this section KPM has its default Jackson kernel. The models are the open Heisenberg
chain and the J1-J2 chain with $J_2=0.3$.

Plain KPM expands in $H$ rescaled onto $[-1,1]$. Its window has the half
width $0.7\,W$, with $W$ the many-body bandwidth, so the calibrated
number of moments is $n=2.59\,W/\delta$: 248 at 14 sites and 434 at 24
sites of the J1-J2 chain. $W$ grows with the number of sites, so the
number of steps does too. The vectors $T_n(H)B|GS\rangle$ are truncated
at every step. On the J1-J2 chain plain KPM is 0.88, 5.6e-2 and 3e-4 of
its peak off at `maxm` 8, 16 and 32 on 14 sites, and 0.13 and 1.3e-2 at
`maxm` 16 and 32 on 24 sites. The rule file `.claude/rules/dynamics.md`
has the numbers of longer chains: 2.5 to 18 percent at `maxm=30` on 24 to
40 sites.

The filtered route (`kpm_energy_truncate`, the energy truncation of
Holzner and coworkers) moves the window to $[E_0,E_0+W_s]$ and projects
every Chebyshev vector back into it, with 3 sweeps and a local Krylov
space of 10 at the defaults. It has three problems. It is slower than
plain KPM: 5 to 26 s against 1.2 to 2.0 s on 14 sites, and 16 to 206 s
against 2.8 to 15 s on 24 sites. It has no doubling check. And when the
window is a bit too small the weight outside piles up at the edges,
silently (`docs/known_issue_kpm_energy_truncation_window.md`). At modest
bond dimension it is not reliably more accurate than plain KPM either:
3.6e-2 to 4.5e-2 against 5.6e-2 at `maxm=16` on 14 sites, but 0.33
against 0.13 at `maxm=16` on 24 sites. These runs also show an error
that depends on the window. With the window $0.45\,W$, which leaves 3e-6
to 4e-6 of the weight outside, the curve at `maxm=32` on 14 sites is
2.7e-3 to 5.0e-3 (J1-J2, two runs) and 2.3e-2 (Heisenberg) off, where
the window $0.7\,W$ gives 2e-4 and 4e-4. On the Heisenberg chain it
does not fall with `maxm`: 2.8e-2 at 16 and 2.3e-2 at 32. Nothing warns.
The weight outside is far below the percents of the known issue, so this
may be another mechanism. It was not diagnosed.

## What others have done

Only what was opened and read is cited here. Where only the abstract was
read, this is said.

**The expansion itself exists.** Ganahl, Thunstrom, Verstraete, Held and
Evertz (Phys. Rev. B 90, 045144, arXiv:1403.1209) propose in their
sections II C and III B 4 a Chebyshev expansion in the exponential in
place of $H$, with the stated aim that "the energy truncation step can
be completely omitted". They first take $e^{-\tau(H-E_0+\epsilon)}$
itself, with the ground state near the edge of the interval and a small
shift $\epsilon$ to stay away from it. They drop it for a spectral
function with a particle and a hole part, since each part then has a
jump at the edge, and expand $f(H)=1-e^{-\tau(H-E_0)}$, with the ground
state at the center. The exponential is applied with a first-order
Trotter decomposition at $\tau=0.01$. At that
$\tau$ the map is nearly linear, so the resolution is nearly uniform,
and many moments are needed: 1000 to 1500 at bond dimension 300 for the
single impurity Anderson model, extended by linear prediction. The curve
agrees with the one of the usual expansion. They note that a second-order
decomposition would allow a larger $\tau$. Three things are different
here: the ground state sits near the edge and the whole interval is
used, which a ground-state correlator with positive frequencies only
allows, $\tau$ is of order $1/\omega_{max}$ and not 0.01, and the step
is a TDVP step, which takes couplings of any range. Their shift
$\epsilon$ is one of the two uses of the margin below. Two web searches
found no later paper that uses or measures this expansion.

**Chebyshev vectors against time evolution.** Wolf, Justiniano,
McCulloch and Schollwock (Phys. Rev. B 91, 115144, arXiv:1501.07216) show
that the Chebyshev recursion becomes a time evolution in a certain limit,
and that placing the ground state at the edge of the interval lowers the
expansion order by a factor of about 6. They call the energy truncation
"strongly prone to errors" and avoid it. Their conclusion for matrix
product states is that the Chebyshev recursion is inferior to time
evolution: they "observe a much higher entanglement production in the
Chebyshev recursion than in standard time evolution" and name "an
unfavorable error accumulation in the Chebyshev recursion that requires
computations at higher accuracy" as the main reason. They add that the
gain of the edge setup does not make up for this. Our measurements below
agree with the error accumulation. For exact vectors we find the same
entanglement in the Chebyshev vectors and in the real-time states.

**The same expansion from scalar data.** Bailas, Hashimoto and Ishikawa
(Prog. Theor. Exp. Phys. 2020, doi:10.1093/ptep/ptaa044,
arXiv:2001.11779) reconstruct
smeared spectral functions of lattice QCD from Euclidean correlators with
shifted Chebyshev polynomials $T_n(2z-1)$ of the transfer matrix
$z=e^{-H}$. This is our expansion with the moments built from the
samples $G(k\tau)$. They state the bound $|\langle T_j\rangle|\le 1$ and
impose it as a constraint of a fit, since the direct combination fails:
the statistical error grows by a factor of about 3 per order, and at
order 12 "a cancellation of four orders of magnitudes takes place".

**The filtered route.** Holzner, Weichselbaum, McCulloch, Schollwock and
von Delft (Phys. Rev. B 83, 195115, arXiv:1101.5895) is the source of
`kpm_energy_truncate`. Only its abstract was read for this note. The
port in the repository was made from the paper.

**A recent Chebyshev tensor network method.** Yang, Wu, Sun, Wang, Li,
von Delft, Mendl and Shuai (arXiv:2611.23975, abstract only) run the
Chebyshev recursion inside the tangent space of the ground state of a
tree tensor network, to avoid the compression of the vectors. This is the
idea of `submode="TASK"` with a Chebyshev recursion in place of the
Lanczos one.

**Code.** MPSToolkit.jl (github.com/jayren3996/MPSToolkit, MIT license on
the repository page) has a Chebyshev module with Jackson damping and an
energy-window projection, in $H$ and not in $e^{-\tau H}$. Only its
repository page was read, not its sources. A web search found no
Chebyshev spectral function in TeNPy, ITensorMPS.jl, block2 or MPSKit.jl;
their repositories were not read. There is no implementation to mirror.

**Krylov methods in the imaginary-time propagator, abstracts only.**
Wagman (arXiv:2406.20009) runs the Lanczos algorithm on the transfer
matrix of lattice QCD for the spectrum, with a filter for spurious
eigenvalues. Sobczyk and Roggero (Phys. Rev. E 105, 055310,
arXiv:2110.02108) reconstruct spectral densities with Chebyshev
polynomials and error bounds, in $H$. Neither treats our recursion on
states.

**Imaginary-time MPS data, abstract only.** Wolf, Go, McCulloch, Millis
and Schollwock (Phys. Rev. X 5, 041032, arXiv:1507.08650) converge the
loop of dynamical mean-field theory on the imaginary axis with
imaginary-time evolved matrix product states, which generate less
entanglement than computations on the real axis, and then take the
real-frequency information from one final real-time evolution. So there
the answer to the continuation of imaginary-time MPS data is a real-time
run, which is also where this note ends.

Not checked, so not cited as support: the other Chebyshev MPS papers
(Braun and Schmitteckert, Xie and coworkers, Halimeh, Kolley and
McCulloch), the Krylov-projected quantum Monte Carlo of Blunt, Alavi and
Booth, and the complex-time evolution papers behind `submode="TDZ"`. No
paper that continues imaginary-time MPS data numerically was read, so
that comparison is argued below from the conditioning only.

## The method

### The map and the recursion

We take $y=e^{-\tau(H-E_0)}$, whose spectrum is in $(0,1]$ for any $H$
when $E_0$ is the exact ground-state energy, and expand in

$$x=a\,(2y-1),\qquad 0<a\le 1 .$$

The ground state is at $x=a$ and the high energies are squeezed toward
$x=-a$. With $|t_0\rangle=B|GS\rangle$, $|t_1\rangle=x|t_0\rangle$ and

$$|t_{n+1}\rangle = 4a\,y|t_n\rangle-2a\,|t_n\rangle-|t_{n-1}\rangle ,$$

the moments are $\mu_n=\langle GS|A|t_n\rangle$. One step is one
application of $y$ and one sum of three states. For an autocorrelator
$y$ is Hermitian, so the doubling identities
$\mu_{2n}=2\langle t_n|t_n\rangle-\mu_0$ and
$\mu_{2n+1}=2\langle t_n|t_{n+1}\rangle-\mu_1$ hold, and the recursion
runs to half of the order, as in `kpm_accelerate`.

The proposal had $a=1$. We will see below that $a<1$ is needed.

### What the vectors are

With $x=\cos\theta$ the vector is
$|t_n\rangle=\cos(n\,\theta(H))\,B|GS\rangle$, meaning that it is the
real part of a real-time evolution for the time $n$ under the operator
$\theta(H)$. For $a=1$,

$$\theta(\omega)=\arccos(2e^{-\tau\omega}-1),\qquad
\frac{d\theta}{d\omega}=\tau\sqrt{\frac{y}{1-y}} .$$

Since $|T_n|\le 1$ on the whole spectrum, the recursion does not damp the
high energies. It only freezes their phase, since $d\theta/d\omega$ goes
to zero as $e^{-\tau\omega/2}$. The components at low energy keep
dephasing. You can think of $n\,d\theta/d\omega$ as the real time that
the components at the energy $\omega$ have been evolved for.

This settles the claim about the bond dimension. The vectors are linear
combinations of imaginary-time evolved states, but with coefficients of
alternating sign that grow as $5.83^n$ (see the continuation below), so
the low entanglement of each term says nothing about the sum. This is
the analytic reading. The check on 14 sites below is consistent with it
but cannot prove it, since every family of vectors is saturated there.
What the verdict rests on is the error of the curves at a fixed bond
dimension.

### The resolution

The Jackson kernel has the width $\pi/n$ in $\theta$, so in energy

$$\delta\omega(\omega)=\frac{\pi}{n}\Big/\frac{d\theta}{d\omega}
=\frac{\pi}{n\tau}\sqrt{\frac{1-y}{y}}
=\frac{\pi}{n\tau}\sqrt{e^{\tau\omega}-1},$$

which is $(\pi/n)\sqrt{\omega/\tau}$ at small $\omega$, as proposed. This
was checked on single poles: the measured full width at half maximum is
0.998 to 1.010 of the formula for $\tau\omega$ from 0.05 to 2 at $n=50$
and $n=200$, and 0.957 at $\tau\omega=4$ with $n=50$, where the map bends
over the width of the line. A pole closer to $\omega=0$ than its own
width merges with its mirror image at $-\theta$ and is no longer a line.
The width goes to zero at $\omega=0$ and grows as $e^{\tau\omega/2}$ at
large $\omega$.

The comparison with the filtered route needs care. At $\omega=1/\tau$ the
width is $1.31\,\pi/(n\tau)$. The filtered route with the window
$W_s=1/\tau$ has the width $0.5\,\pi/(n\tau)$ at the center of its
window, so the factor 2.6 of the proposal holds against the center of
that window. But the filtered window must contain the whole weight of the
correlator, so $W_s=1/\tau$ is not a setting one can use, and plain KPM
also narrows toward the ground state (0.70 of the requested width at
$x_0=-0.71$). The fair comparison is the number of steps for the same
`delta` at the top of the region of interest.

### The number of steps and the choice of tau

A resolution $\delta$ at the energy $\omega$ needs
$n=(\pi/\delta\tau)\sqrt{e^{\tau\omega}-1}$. This is smallest at
$\tau\omega=1.59$, where $n=3.9\,\omega/\delta$. For a full width of
$2\delta$ of the Jackson line it is $4.6\,\omega/\delta$, and for the
Lorentzian reconstruction below at 1 percent it is $5.7\,\omega/\delta$.
So $\tau$ is set by the top of the region of interest,
$\tau\simeq 1.6/\omega_{max}$, and the number of steps does not depend
on the number of sites. Plain KPM needs $2.59\,W/\delta$. On the J1-J2
chain with $\omega_{max}=3$ this is 120 to 170 moments against 248 at 14
sites and 434 at 24 sites. The filtered route with the window $0.45\,W$
uses 81 and 141 moments on the same chains. A window anchored at the
ground state narrows toward it as $(\pi/n)\sqrt{\omega W_s}$, the same
law as here with $W_s$ in place of $1/\tau$. So against the filtered
route the gain is not in the number of steps. It is that nothing has to
be projected out.

Above $\omega_{max}$ the resolution is lost exponentially. At this
$\tau$ a feature at $3\,\omega_{max}$ needs 1.8 times the moments of its
own best $\tau$, and a feature at $6\,\omega_{max}$ needs 10 times.

### How an error grows: the margin a

An error $|e\rangle$ made at step $k$ propagates to step $n$ as
$U_{n-k}(x)|e\rangle$, with $U_m$ the Chebyshev polynomial of the second
kind, and $|U_m(\cos\theta)|\le\min(m+1,\,1/\sin\theta)$. Inside the
interval the growth is bounded by $1/\sin\theta$. At the two ends it is
linear in $m$. Plain KPM keeps the whole spectrum inside $|x|\le 0.71$,
so its factor is at most 1.4. The exponential map sends the bulk of the
many-body spectrum to $x\to-1$: the top of the band sits at
$1/\sin\theta=e^{\tau W/2}/2$, which is 5.5 for $\tau W=4.8$ (14 sites,
$\tau=0.5$), 61 for $\tau W=9.6$ (14 sites, $\tau=1$) and 80 to 100 at
30 sites with $\tau=0.5$. An error at the excitation energy $\omega_e$
grows by $e^{\tau\omega_e/2}/2$, so what matters is how high in energy
the truncation puts its error.

This was measured with exact $y$ and a Schmidt truncation of the vector
after every step, on 14 sites (see the measurements). At $\tau=1$ and
$a=1$, 46 to 63 percent of the levels sit at $x<-0.99$, which is
$\omega>5.3$. On the J1-J2 chain the error vector at step 100 has 85 to
97 percent of its weight there and its norm is 5 to 7 times
$|B|GS\rangle|$. The moments reach 55 to 194 times $\mu_0$ at bond
dimension 32 and $n=200$ on the two chains. At $\tau=0.5$ no level is at
$x<-0.99$ on 14 sites, and the recursion at $a=1$ stays at the bound at
bond dimension 16 and 32. At bond dimension 8, where each truncation
drops percents of the weight, it does not: the moments reach 11 times
$\mu_0$ at $n=200$ on both chains. So the claim "bounded exactly" holds
for exact vectors only. With truncated vectors the recursion at $a=1$
can leave the bound. Whether it does depends on $\tau$, on how high in
energy the truncation error sits, and on how large it is.

The MPS route shows the same. At $\tau=1$ and $a=1$ the moments leave
the bound at step 56 on 24 sites at `maxm=32`, and at steps 62 and 79 on
14 sites at `maxm` 16 and 32. At $\tau=0.5$ and $a=1$ they reach 1.09
and 1.86 times $\mu_0$ at `maxm=8` with 100 and 200 moments on the
J1-J2 chain, and they stay at the bound from `maxm=16` on, up to $n=240$
on 24 sites. In the
unstable runs the error sits at high energy, where $B|GS\rangle$ has no
weight. So the moments read as $\langle GS|A|t_n\rangle$ stay usable
(the curve from them is 3e-2 to 0.10 off at half the order), and the
doubled moments, which read the norm of the vectors, are lost.

The cure is the margin $a<1$, which keeps the spectrum inside
$|x|\le a$ and bounds the growth by $1/\sqrt{1-a^2}$: 2.3 at $a=0.9$ and
3.2 at $a=0.95$. With $a=0.9$ every run stays at the bound: the exact
runs at bond dimension 8, 16 and 32 with both $\tau$, and the MPS runs
at `maxm` 8 to 64. The errors at $\tau=1$ are then within a factor of 2
of the ones at $\tau=0.5$ (1.3e-2, 4.8e-2 and 5e-4 for the three MPS
runs above). The price is
small. The ground state is no longer at the edge, so the width at
$\omega=0$ is $(\pi/n)\sqrt{1-a^2}/(2a\tau)$ in place of zero, 1.5e-2
at $n=100$ and $\tau=0.5$. With exact vectors on 14 sites at $n=100$ and
$\tau=0.5$ the error of the curve goes from 3.3e-3 to 5.9e-3 (J1-J2) and
from 7.6e-3 to 1.4e-2 (Heisenberg) when $a$ goes from 1 to 0.9, and it
is 1e-3 to 1.6e-3 at $n=200$.

### A ground-state energy that is too high

A variational $E_0$ lies above the exact one by some $\Delta$. A
component of the vector on a state below $E_0$ then has $y>1$ and $x>1$,
where $T_n$ grows as $\cosh(2n\sqrt{\tau\Delta})$ for $a=1$. With 0.25
percent of the weight of the start on such a state, $\Delta=10^{-3}$,
$\tau=0.5$ and $n=200$ the moments reach 9 times $\mu_0$ (the formula
gives 9.6). The margin cures this too: $a$ covers every
$\Delta\le\ln\big((1+1/a)/2\big)/\tau$, which is 0.11 at $a=0.9$ and
$\tau=0.5$. The same holds for an operator $B$ that leaves the sector of
the ground state toward a sector with a lower level, which a conserved
sector can produce.

### The elastic line

The component of $B|GS\rangle$ on the ground state sits at $y=1$ and
gives every moment the constant $\langle A\rangle\langle B\rangle T_n(a)$.
It is cleaner to remove it from the start,
$|t_0\rangle=(B-\langle B\rangle)|GS\rangle$, and to add the line
$\langle A\rangle\langle B\rangle$ at $\omega=0$ with the requested
broadening at the end. A truncated ground state is not an eigenstate of
$y$, so without this the line would drift with $n$. In the runs here
$\langle S^z_c\rangle=0$, so this was not exercised.

### Where the analytic continuation goes

The moments are linear combinations of the imaginary-time correlator,
$\mu_n=\sum_{k\le n}c_{nk}\,G(k\tau)$ with
$G(k\tau)=\langle A\,e^{-k\tau(H-E_0)}B\rangle$. The sum of the
$|c_{nk}|$ is $T_n(3)=5.83^n/2$, checked for $n$ = 5, 10, 20 and 40. So
building $\mu_n$ from scalar samples loses 0.77 digits per moment, and
100 moments would need $G$ to 77 digits. This is the instability of the
continuation from scalar data, and it is what Bailas and coworkers meet.

The recursion on states does not form these sums. Each step applies an
operator of norm at most 1 and subtracts two states, and an error grows
by at most the factor of the previous section, which is polynomial in
$n$ and bounded with the margin. So the moments are obtained with the
accuracy of the vectors and not with the accuracy of
$G$ divided by $5.83^n$. The information that scalar samples have lost
is still in the states.

The continuation is not made well-posed by this. Its conditioning
returns as the resolution: the width grows as $e^{\tau\omega/2}$, so at a
fixed $\tau$ a line at the energy $\omega$ needs a number of moments that
grows exponentially with $\tau\omega$. In practice a few hundred
moments resolve energies up to 2 to 3 times $1/\tau$.

### The error of the imaginary-time step

One step applies $y$ by two-site TDVP with the imaginary step
`dt = -1j*tau` (`session.tdvp_step`, the Lanczos route for a Hermitian
$H$), followed by the factor $e^{\tau E_0}$. This was checked against the
exact $\langle b|y|b\rangle$ and $\langle b|y^2|b\rangle$: at 10 sites
with the full bond dimension the step is exact to 2e-12, and at 14 sites
it is 1.3e-5, 6e-8 and 1e-11 off at `maxm` 8, 16 and 32. At 24 sites it
is 1.6e-7 and 1.6e-9 at `maxm` 16 and 32.

The step error is not what limits the curve. Splitting the step in 2 or 4
substeps leaves the error of the curve where it was: 0.30, 0.31 and 0.32
at `maxm=8`, 3.7e-2, 3.6e-2 and 3.8e-2 at `maxm=16`, and 2e-4 for all
three at `maxm=32` (J1-J2, 14 sites), and 6.9e-3 against 6.8e-3 at
`maxm=32` on 24 sites. The error is the truncation of the vectors
$|t_n\rangle$: the runs with exact $y$ and a Schmidt truncation give
0.22, 3.0e-2 and 2e-4, so TDVP and the sum of the session add at most 40
percent. TDVP is a map that depends on the state and is not one fixed
Hermitian operator, and the doubling gap measures the sum of all of
this.

For a term of $H$ that skips a site the start takes the global subspace
expansion of the start rule in `.claude/rules/dynamics.md`, before each
of the first two steps. The prototype does this on the J1-J2 chain.

## The reconstruction

The Jackson kernel in $x$ gives the width of the section on the
resolution, which is not uniform, and its curve has a second problem at
$a=1$: the Jacobian $d\theta/d\omega$ diverges as $1/\sqrt{\omega}$ at
$\omega=0$, so any tail of the kernel at $\theta=0$ gives a spike there.
Away from that point the Jackson curve agrees with the exact poles
broadened by Gaussians of its own width to 2.5 to 3.4 percent of the
peak, which is the difference between the Jackson line and a Gaussian.

The package rule is that `delta` is the same Lorentzian broadening on
every submode. This is reached by projecting the target on the
polynomials. With

$$f_\omega(x)=L_\delta\big(\omega-E(x)\big),\qquad
E(x)=-\frac{1}{\tau}\ln\frac{1+x/a}{2},$$

and $f_\omega(x)=\sum_n a_n(\omega)T_n(x)$, the curve is
$C(\omega)=\sum_n a_n(\omega)\mu_n$, which is exact when the sum is
complete. The coefficients are computed by Chebyshev-Gauss quadrature, a
cosine transform of $f_\omega$ on the nodes, once per frequency.

The decay of $a_n(\omega)$ says where $n$ resolves `delta`. The poles of
the Lorentzian sit at $\mathrm{Im}\,\theta=\delta\,d\theta/d\omega$, so
$|a_n|\sim\exp(-n\,\delta\,d\theta/d\omega)$. At $\delta=0.1$ and
$\tau=0.5$ the formula gives the rates 0.22, 0.094, 0.062, 0.038, 0.027
and 0.020 per moment at $\omega$ = 0.1, 0.5, 1, 2, 3 and 4, and the
measured decay of the coefficients is within 8 percent of them. So the
coefficients fall below 1 percent of their start at $n$ = 21, 49, 74,
121, 172 and 233. The logarithm in $E(x)$ is singular at $x=-a$, which
gives a tail that is not geometric. It was measured at 1e-7 to 1e-8 of
the first coefficients, so it does not matter.

With exact vectors on 12 sites at `delta=0.1`, the error of the curve
against the exact Lehmann sum is:

| model | $\tau$ | $n=50$ | $n=100$ | $n=200$ |
|---|---|---|---|---|
| Heisenberg | 0.25 | 0.14 | 2.4e-2 | 6e-4 |
| Heisenberg | 0.5 | 6.5e-2 | 8.6e-3 | 3e-4 |
| Heisenberg | 1 | 4.2e-2 | 9.3e-3 | 1.4e-3 |
| Heisenberg | 2 | 0.12 | 2.4e-2 | 5.5e-3 |
| J1-J2 | 0.25 | 0.10 | 1.0e-2 | 9e-4 |
| J1-J2 | 0.5 | 7.3e-2 | 5.5e-3 | 2e-4 |
| J1-J2 | 1 | 5.7e-2 | 5.4e-3 | 8e-4 |
| J1-J2 | 2 | 7.1e-2 | 1.2e-2 | 8.7e-3 |

99.9 percent of the weight is below 3.0 (Heisenberg) and 2.4 (J1-J2), so
the best $\tau$ is 0.5 to 1, as $1.6/\omega_{max}$ says. Plain KPM uses
204 and 211 moments on these chains for its Jackson line. Where $n$ is
too small the sum rings and goes negative, by up to 2 percent of the peak
in these runs. A Jackson damping of the coefficients removes the ringing
but costs too much resolution (0.09 to 0.22 at $n=100$), so it is not the
fallback. The honest fallback is a broadening that grows with the energy,
$\delta(\omega)=\max\big(\delta,\,4.6/(n\,d\theta/d\omega)\big)$, with a
warning that names the energy above which it applies.

**Plain KPM has this reconstruction already.** For the linear map of
plain KPM the same projection has a closed form, and it is in the
package: `kernel="hodc"` with `hodc_order=1` is the Lorentzian of half
width `hodc_eta`, which defaults to `delta` (`algebra/kpm.py`, the
high-order delta-Chebyshev kernel at its first order). With exact
moments and the calibrated number of them it returns the Lehmann sum
with the Lorentzian of `delta` to 0.6, 1.2 and 0.4 percent of the peak
on the 14-site J1-J2 and Heisenberg chains and the 24-site J1-J2 chain.
The other kernels are other lines, as they are meant to be: from the
same moments the default Jackson curve differs from that Lorentzian by
0.39 to 0.93 of the peak, `"lorentz"` by 0.19 to 0.47, and `"hodc"` at
its default order 6 by 0.6 to 1.4. On the window of the filtered route
`hodc_order=1` gives the Lorentzian to 0.2 to 1.1 percent too. So the
uniform broadening that this method was meant to bring exists for every
KPM route, as post-processing of the same moments.

This matters for every comparison below. The Lorentzian line weighs the
high moments less than the Jackson line does, and those are the moments
that the truncation gets wrong. From the same truncated moments of plain
KPM the error of the `hodc_order=1` curve is 0.45 to 0.8 of the error of
the Jackson curve, each relative to its own peak. A comparison of two routes
is fair only at the same line shape.

## The cost

A step of plain KPM is one sketched sum with an MPO product, linear in
the MPO bond dimension $w$. A step here is one two-site TDVP step, which
is also linear in $w$ and runs a local Lanczos solve on every bond in two
half sweeps, and one sum of three states. A step of the filtered route is
a sketched step and 3 projection sweeps with a local Krylov space of 10.
Measured per step on `"python"`, one core, in seconds:

| chain, `maxm` | plain KPM | this method | filtered ($0.45\,W$) | TD, split |
|---|---|---|---|---|
| 14 sites, 8 | 0.010 | 0.06 | 0.12 | 0.06 |
| 14 sites, 16 | 0.011 | 0.10 | 0.18 | 0.09 |
| 14 sites, 32 | 0.016 | 0.23 | 0.40 | 0.19 |
| 24 sites, 16 | 0.013 | 0.25 | 0.23 | 0.12 |
| 24 sites, 32 | 0.040 | 0.78 | 0.65 | 0.32 |
| 24 sites, 64 | 0.07 to 0.21 | 3.8 | 2.9 | 1.4 |

These are run times divided by the number of steps. So a step costs 0.5
to 1.3 times a step of the filtered route, 6 to 55 times a step of plain
KPM, with a ratio that grows with `maxm`, and 1 to 2.6 times a real-time
step of 0.1. The dependence on $w$ was not measured. The number of steps
is $n/2$ with the doubling: about $2.9\,\omega_{max}/\delta$ here,
$1.3\,W/\delta$ for plain KPM, and 300 for the split evolution at the
default `dt=0.1` and `delta=0.1`. For the whole curve at 24 sites and
`maxm=32` this gives 30 to 47 s for this method, 6 to 9 s for plain KPM,
46 to 62 s for the filtered route and 97 s for the split evolution. The
steps saved against plain KPM are a factor of 2.5 at 14 sites and of 3.6
at 24 sites, and the factor grows as the number of sites. With a step that costs 20 to 55
plain steps the method is cheaper than plain KPM only at several hundred
sites, if at all.

The memory is three to four vectors at `maxm`, as in plain KPM.

## The measurements

### The entanglement of the vectors

With exact vectors on 14 sites we compare the half-chain entropy and the
weight outside the 16 largest Schmidt values, for the vectors of this
method, of plain KPM, and of a real-time evolution. The orders are
matched in resolution: orders up to twice the one that resolves
`delta=0.1` at $\omega=2$, orders up to the calibrated 240 and 248 of
plain KPM, and times up to $4.6/\delta$. The numbers are the largest
over 5 orders or times, and over 2 orders for the map $1-y$.

| vectors | Heisenberg, $S$ | weight lost at 16 | J1-J2, $S$ | weight lost at 16 |
|---|---|---|---|---|
| ground state | 0.76 | 1e-8 | 0.75 | 2e-8 |
| $T_n(H)B\vert GS\rangle$, plain KPM | 1.97 | 1.8e-3 | 2.11 | 4.7e-3 |
| $\vert t_n\rangle$, $\tau=0.5$ | 2.01 | 7.7e-3 | 1.79 | 3.7e-3 |
| $\vert t_n\rangle$, $\tau=1$ | 1.81 | 4.8e-3 | 2.13 | 9.0e-3 |
| map $1-y$ of Ganahl and coworkers | 1.53 | 3.0e-3 | 1.76 | 2.9e-3 |
| $e^{-iHt}B\vert GS\rangle$ | 1.85 | 2.0e-3 | 1.70 | 2.7e-3 |
| $\cos(Ht)B\vert GS\rangle$ | 1.99 | 4.0e-3 | 1.95 | 3.1e-3 |

The entropies are the same within 30 percent and the lost weights
within a factor of 2 to 4, with no order between the families. So on
this size the vectors of this method are not less entangled than the
ones of plain KPM. At bond dimension 8 every family loses 2 to 7 percent of the weight
at its worst order, and 1e-5 to 7e-5 at 32. The limit of this check is
the size: on 14 sites the excitation has crossed the chain several times
at these orders, so every family is at its saturated entanglement.

### The truncated recursion with exact y

Here $y$ is applied exactly and the vector is cut to the bond dimension
$\chi$ after every step, on 14 sites. This is the best the method can do,
since TDVP only adds error. The error of each curve is against the curve
of the same route and the same reconstruction with exact vectors.

| route | J1-J2, $\chi=8$ | $\chi=16$ | $\chi=32$ | Heisenberg, $\chi=8$ | $\chi=16$ | $\chi=32$ |
|---|---|---|---|---|---|---|
| plain KPM, Jackson, $n$ = 248 and 240 | 0.84 | 5.1e-2 | 4e-4 | 0.77 | 5.5e-2 | 7e-4 |
| plain KPM, Lorentzian, same moments | 0.50 | 3.4e-2 | 3e-4 | 0.61 | 4.4e-2 | 6e-4 |
| $\tau=0.5$, $a=1$, $n=100$ | 0.22 | 3.2e-2 | 2e-4 | 0.35 | 4.9e-2 | 6e-4 |
| $\tau=0.5$, $a=0.9$, $n=100$ | 0.25 | 3.6e-2 | 2e-4 | 0.36 | 4.4e-2 | 4e-4 |
| $\tau=1$, $a=1$, $n=200$ | 1.0 | 2.4 | 1.4 | 6.3 | 3.6 | 5.4 |
| $\tau=1$, $a=0.95$, $n=200$ | 0.23 | 4.6e-2 | 3.6e-3 | 0.36 | 5.6e-2 | 6.2e-3 |
| $\tau=1$, $a=0.9$, $n=200$ | 0.24 | 3.4e-2 | 5e-4 | 0.31 | 6.6e-2 | 1.1e-3 |

The rows to compare are the second and the fourth, which have the same
line shape. At $\chi=16$ they are equal, 3.4e-2 against 3.6e-2 and
4.4e-2 against 4.4e-2, and at $\chi=32$ too. So with an exact step the
method has the truncation error of plain KPM, with 2.5 times fewer
steps. Only at $\chi=8$, where both are useless, it is 1.7 to 2 times
better. The first row
is larger because of its kernel, not because of its vectors.

### MPS on "python", 14 sites

The recursion runs on the session of `itensor_version="python"`:
`tdvp_step` for $y$ and `sum_mps_weighted` for the three-term sum, at
$\tau=0.5$, $a=0.95$, $n=100$. The sum took the sketch, since the
session is on `compress_method="auto"`. The baselines are the public
submodes at the same `maxm`, with their defaults, and the KPM routes
with two kernels. Every error is against the exact curve of the same
line shape: the same reconstruction of the exact moments for the
Chebyshev routes, and the exact Lehmann sum with a Lorentzian for the
others. All rows but the two Jackson rows have the Lorentzian of
`delta`. J1-J2 chain, error and time in seconds:

| route | `maxm=8` | `maxm=16` | `maxm=32` |
|---|---|---|---|
| plain KPM, Jackson | 0.88, 1.2 s | 5.6e-2, 1.4 s | 3e-4, 2.0 s |
| plain KPM, `hodc_order=1` | 0.52 | 3.7e-2 | 2e-4 |
| filtered KPM, window $0.7\,W$, Jackson | 0.35, 6.8 s | 4.5e-2, 11 s | 2e-4, 26 s |
| filtered KPM, window $0.7\,W$, `hodc_order=1` | 0.27 | 4.0e-2 | 2e-4 |
| filtered KPM, window $0.45\,W$, `hodc_order=1` | 0.31, 5.0 s | 3.6e-2, 7.1 s | 2.0e-3, 16 s |
| this method | 0.30, 3.2 s | 3.7e-2, 5.0 s | 2e-4, 11 s |
| TD, `split=True` | 7.3e-2, 17 s | 1.2e-2, 26 s | 9e-4, 57 s |
| TD | 0.11, 35 s | 1.7e-2, 55 s | 1.1e-3, 114 s |
| TASK | 0.41, 0.9 s | 8.1e-2, 1.8 s | 1.7e-2, 3.8 s |
| CVM_explicit, 40 frequencies | 0.34, 104 s | 4.6e-2, 229 s | 2e-4, 322 s |

A kernel is post-processing, so a row with `hodc_order=1` has the time
of the Jackson row above it. The error of this method against the
Lorentzian itself, which adds the finite $n$, is 0.30, 4.1e-2 and
4.9e-3. The numbers of the truncated recursion with exact $y$ (0.22 to
0.25, 3.0e-2 to 3.6e-2 and 2e-4) are reproduced within 40 percent, so
the MPS route has little error of its own beyond the truncation. A run
with one stream of random states over the steps of the sum, in place of
the same states at every step, moved the error by at most 15 percent.
The doubling gap is 0.20, 5.4e-2 and 3e-4. The bond dimension of
$|t_n\rangle$ is `maxm` from the first step on, since
$S^z_c|GS\rangle$ already fills it.

The Heisenberg chain, with the same settings:

| route | `maxm=8` | `maxm=16` | `maxm=32` |
|---|---|---|---|
| plain KPM, Jackson | 0.73 | 5.9e-2 | 9e-4 |
| plain KPM, `hodc_order=1` | 0.58 | 4.8e-2 | 7e-4 |
| filtered KPM, window $0.7\,W$, Jackson | 0.32 | 3.6e-2 | 4e-4 |
| filtered KPM, window $0.7\,W$, `hodc_order=1` | 0.38 | 5.7e-2 | 5e-4 |
| filtered KPM, window $0.45\,W$, Jackson | 0.37 | 2.8e-2 | 2.3e-2 |
| this method | 0.46 to 0.52 | 3.7e-2 to 4.5e-2 | 5e-4 |
| TD, `split=True` | 0.22 | 1.3e-2 | 1.4e-3 |
| TD | 0.23 | 1.7e-2 | 1.4e-3 |
| TASK | 0.38 | 0.16 | 2.4e-2 |

The range of this method is over $\tau$ of 0.25 and 0.5, $a$ of 0.95 and
1, and 1 to 4 substeps. Its gaps are 0.23 to 0.33, 4.7e-2 to 7.2e-2 and
6e-4 to 1.8e-3.

On both chains the three Chebyshev routes with the Lorentzian line are
within 1.6 times of each other at `maxm` of 16 and 32, apart from the
error of the window $0.45\,W$ at `maxm=32`. The split evolution is 3 to 4 times better
at `maxm=16`.

All times of this note are from one core of a shared workstation. Runs
that were repeated differ by up to 1.6 times in time, and once by 3
times, so a ratio of times below 2 says nothing. The cost is compared by
run time. The local matrix-vector products were not counted.

### MPS on "python", 24 sites

The J1-J2 chain at 24 sites, where $\tau W=8.4$ at $\tau=0.5$, with
$a=0.9$ and $n=120$. The reference is a Lanczos continued fraction of 400
steps in the $S^z=0$ sector (2.7 million states), converged to 2e-7 of
the peak between 300 and 400 steps and checked against the dense Lehmann
sum at 14 sites to 3e-11. The exact moments of the Chebyshev routes are
taken from the Ritz values and weights of the same Lanczos run, which
reproduce the dense moments at 14 sites to 1e-13.

| route | `maxm=16` | `maxm=32` | `maxm=64` |
|---|---|---|---|
| plain KPM, Jackson, $n=434$ | 0.13, 2.8 s | 1.3e-2 to 1.5e-2, 5.6 to 8.7 s | 1.9e-3, 15 to 45 s |
| plain KPM, `hodc_order=1` | 6.1e-2 | 6.5e-3 | 9e-4 |
| filtered KPM, window $0.45\,W$, Jackson | 0.33, 16 s | 1.7e-2, 46 s | 7e-4, 206 s |
| filtered KPM, window $0.45\,W$, `hodc_order=1` | 9.3e-2 | 6.6e-3 | not run |
| this method | 8.1e-2 to 8.5e-2, 10 to 15 s | 6.9e-3 to 7.9e-3, 30 to 47 s | 2e-4, 225 s |
| TD, `split=True` | 1.8e-2, 35 s | 3.4e-3, 97 s | 8e-4, 430 s |
| TASK | 0.12, 2.5 s | 9.0e-2, 7.7 s | 4.6e-2, 26 s |

The two numbers of this method are with and without one stream of
random states for the sums. With `maxm` and `kpmmaxm` both at 96 and at
128, plain KPM with the Jackson kernel is 2e-4 and 1e-4 off, in 96 s and
64 s, two times that show the spread of the shared machine. With
`kpmmaxm=64` alone, and the ground state at `maxm` 16 and 32, it is
2.0e-3 off with the Jackson kernel and 8e-4 to 9e-4 with `hodc_order=1`,
in 10 and 21 s, which are the numbers of `maxm=64`. The doubling
gap of this method is 0.34 to 0.44, 4.1e-2 to 6.4e-2 and 1e-3, and the
gap of plain KPM 0.16, 1.8e-2 to 2.0e-2 and 7e-4. The error of this
method against the Lorentzian itself is 8.5e-2, 6.9e-3 and 1.5e-3, the
last one set by $n=120$.

We read three things. First, with the same Lorentzian line the three
Chebyshev routes have the same error at `maxm` 16 and 32: 6.1e-2, 9.3e-2
and 8.1e-2 to 8.5e-2, then 6.5e-3, 6.6e-3 and 6.9e-3 to 7.9e-3. Plain
KPM gets there in a fifth to a quarter of the time. Only at `maxm=64`
this method is ahead, 2e-4 against 9e-4, at 5 to 15 times the time. Second, at the same
`maxm` the split evolution is the most accurate where the truncation
dominates, 3 to 5 times better at `maxm=16` and 2 times at `maxm=32`,
and it stops near 1e-3 at its defaults, where the Chebyshev routes go
on. Third, at the same time plain KPM is ahead of everything: 15 s buy
plain KPM at `maxm=64` (9e-4 to 1.9e-3) or this method at `maxm=16`
(8e-2), and about 100 s buy plain KPM at `maxm=96` (2e-4) or the split
evolution at `maxm=32` (3.4e-3). So on this chain the cheapest way to an
accurate curve is plain KPM with a larger bond dimension, since its
sketched step is so cheap.

## The certificates

**The doubling gap.** It carries over unchanged. In the runs here the
error of the curve is 0.1 to 2.2 times the gap, where plain KPM has 0.6
to 5. So the tolerance `KPM_DOUBLING_TOL` = 1e-3 of plain
KPM can be kept, with a warning that names the bond dimension.

**The bound of the moments.** $|\mu_n|\le\|A^\dagger|GS\rangle\|\,
\|B|GS\rangle\|$ holds for exact vectors, and `check_kpm_moment` raises
above 1.5 times the bound. With $a=0.9$ the moments stayed at the bound
in every run, exact and MPS, at bond dimensions 8 to 64. With $a=0.95$
they did too, but for one exact run at $\tau=1$ that reached 1.3 times
the bound. With $a=0.98$ they reached 1.5 to 4.5 times at $\tau=1$, and
with $a=1$ they left the bound at $\tau=1$, and at $\tau=0.5$ at bond
dimension 8. This is how the instability shows.

**The first moments.** Plain KPM compares $\mu_0$ and $\mu_1$ with exact
brackets of an MPO, since a recursion that closes on one delta function
passes the doubling check. There is no MPO of $y$. The substitute is the
first step against the exact Taylor brackets: for small $\tau$,
$\langle b|y|b\rangle$ is known from $\langle b|(H-E_0)^k|b\rangle$,
$k\le 2$, with nothing truncated. At $\tau\simeq 0.5$ this needs one step
of $\tau/8$ made for the check alone. A simpler test is two runs of the
first step with 1 and 2 substeps. Neither was tried, and which one is
used is open.

**The resolution.** For each frequency the size of the last coefficients
$a_n(\omega)$ against the first says whether $n$ resolves `delta` there.
This is exact and free, and it is what the fallback width and its warning
read.

**The margin.** After the recursion the largest $|\mu_n|/\mu_0$ and the
norm of $|t_n\rangle$ against $|t_0\rangle$ say whether weight sits
outside $|x|\le 1$. With $E_0-\Delta$ in place of $E_0$ and
$\Delta$ from the energy variance of the ground state the margin can be
set from the state itself. This was not tried.

**What is not certified.** As in plain KPM, a cross correlator has no
doubling gap.

## The three backends

`"python"` has everything: `tdvp_step` with an imaginary step, the
environments handed from one step to the next (`env_cache`, to be dropped
after each sum, since the sum changes all tensors), the sketched sum, and
the global subspace expansion of the start rule. The recursion of the
prototype is about 50 lines on the session methods.

v3 has `tdvp_step` with a complex step (TDZ uses it),
`sum_mps_weighted` with the sketch of `mpscpp3/sketch.h`, and
`gse_add_basis`. The recursion can be written once in Python over the
session, as `timedependent.split_series` is, so no new C++ is needed. It
builds its environments at every step, and the step must be called with
`normalize=0`, since the norm of the vector carries the weight. v3 was
not run for this note.

`julia_live` has TDVP (`tdvp.jl`) and the sum by SVD. It is best effort:
the same Python loop over its MPS objects, with no sketch. Whether it
has an entry for one imaginary step was not checked.

Conserved sectors were not run. Two points are read from the code. On
`"python"` the sum needs the projection of `_kpm_project`, as the KPM of
a sector does. And a charged pair in a sector (`kpmsector.py`) needs the
lowest level of the sector that $B|GS\rangle$ lands in to be above
$E_0$ minus what the margin covers.

## The tests

Physics only, as the rule for new tests asks.

- Agreement with `mode="ED"` on two models at 10 to 12 sites with the
  full bond dimension: the Heisenberg chain and a spinless fermion chain
  with a second-neighbor hopping, for an autocorrelator and one cross
  correlator. The tolerance is 1e-2 of the peak, set by $n$.
- The sum rule $\int C(\omega)d\omega=\langle AB\rangle$, which the
  Lorentzian projection keeps through $\mu_0$.
- The same `delta` as `CVM_explicit`: one isolated pole has the full
  width $2\delta$ at two energies.
- A truncated run warns: `maxm=8` on 14 sites has a gap above 1e-3 and
  the warning names the bond dimension.
- The elastic line: a chain in a field, where $\langle S^z_c\rangle$ is
  not zero.
- A second MPS backend at 24 to 30 sites: v3 against `"python"` at
  `maxm=64`, in the full suite, with the small default case at 12 sites.
- The paper benchmark is the single impurity Anderson model of Ganahl and
  coworkers (their figure 6), or the two-spinon continuum of the
  Heisenberg chain, whose boundaries the guide already shows.

## The order of the work

The recommendation is to build nothing. If the method is built all the
same, the order is:

1. The reconstruction as a function of `algebra/kpm.py`, with the
   coefficients, the fallback width and its tests against ED moments.
2. The recursion in Python over the session, on `"python"`, with the
   margin, the elastic line, the start rule and the doubling gap, and
   the ED tests.
3. v3 through the same loop, and the test at 24 to 30 sites.
4. The capability row, experimental until the tests are named, the guide
   section and `docs/numerical_changes.md` if it replaces
   `kpm_energy_truncate`.
5. `julia_live`, best effort.

## Verdict

**Is the method sound.** Yes, with the margin. Every claim of the
proposal was checked. The resolution formula holds to 1 percent. The
Lorentzian reconstruction works and its coefficients say where it is
resolved. The doubling check carries over. The state recursion avoids
the $5.83^n$ loss of the scalar continuation. Two claims do not hold as
stated. The moments are not bounded once the vectors are truncated: at
$a=1$ they left the bound at $\tau=1$ in every MPS run and in every
exact run of 200 moments, and at $\tau=0.5$ at bond dimension 8. The
margin $a=0.9$ cured it in every run. And the entanglement does not
stay low: the vectors are real-time states in a deformed clock, and at a
fixed bond dimension they are truncated as hard as the vectors of plain
KPM.

**Does it beat the filtered route.** Only in handling. It has no window
to choose, so none of the errors that come with a window, and it has a
doubling gap. In
accuracy at the same `maxm` and the same line shape the two are equal
within 1.6 times, and in time within 2.4 times.

**Does it reach the two goals.** The first one in part: the step is
linear in the MPO bond dimension and takes couplings of any range, but
it costs 6 to 55 sketched KPM steps. The second one no. At `maxm=16` it
is 3.7e-2 off on 14 sites and 8e-2 on 24 sites. This is the truncation
of the vectors, and no choice of $\tau$, $a$ or substeps moved it.

**What already in the repository beats it.**

- Plain KPM, at the same `maxm` and at the same time. With the same
  Lorentzian line (`kernel="hodc"`, `hodc_order=1`) it has the same
  error at `maxm` 16 and 32 on both sizes, in a fifth to a third of the
  time. With a larger bond dimension it is far ahead at the same time:
  on 24 sites 9e-4 to 1.9e-3 in 15 to 45 s at 64 and 2e-4 at 96, against
  8e-2 in 10 to 15 s and 2e-4 in 225 s for this method. The ground
  state can stay at a modest `maxm` for this: `kpmmaxm=64` at `maxm=16`
  gives 2.0e-3 (8e-4 with the Lorentzian line) in 10 s. The one cell
  where this method is ahead is `maxm=64` on 24 sites, 2e-4 against
  9e-4.
- At the same `maxm`, `submode="TD"` with `split=True`: 2 to 7 times
  more accurate than every Chebyshev route wherever the error is above a
  few times 1e-3 (`maxm` 8 and 16 on 14 sites, 16 and 32 on 24 sites),
  at 2 to 5 times the time of this method. It stops near 1e-3 at its
  defaults, and below that the Chebyshev routes are better (2e-4 against
  8e-4 to 1.4e-3).
- TASK and `CVM_explicit` do not beat it in these runs. TASK is 3 to 9
  times faster and, from `maxm=16` on, 2 to 230 times less accurate
  (4.6e-2 at `maxm=64` on 24 sites). `CVM_explicit` has the same
  accuracy on 14 sites (0.34, 4.6e-2 and 2e-4) and takes 100 to 320 s
  for 40 frequencies.

So the recommendation is not to build it. Two facts could change this.
A KPM in a low-energy window should pay where $W$ is much larger than
the top of the region of interest, at 40 sites and more, and that regime
was not reached. And the one cell where the method leads is the largest
size with the largest `maxm`. What the proposal was after is there in
two existing pieces. The uniform Lorentzian of `delta` for KPM
is `hodc_order=1`. The accuracy at modest bond dimension is the split
evolution at the same `maxm`, or plain KPM with a `kpmmaxm` that its
cheap step can afford.

What limits these statements: one operator ($S^z$ of a middle site), two
spin chains, one broadening, 14 and 24 sites, `"python"` only, and one
or two runs per cell. A fermion chain with interleaved orbitals and a
chain of 40 sites or more were not run. The entanglement of the vectors
was only compared on 14 sites, where it is saturated.

## Decisions for the author

Each decision is a list of concrete options. The first is the one this
note recommends.

**1. What to build.**

- Nothing: this note stays as the record. The second goal goes to the
  split evolution, to the TASK note, and to the bond dimension of plain
  KPM (decision 3).
- The whole method, experimental, in place of `kpm_energy_truncate`: a
  filtered KPM with no window and with a doubling gap, with no gain in
  accuracy and none for the second goal.

**2. The Lorentzian line of KPM.** `kernel="hodc"` with `hodc_order=1`
gives the `delta` and the line of the other submodes from the same
moments, and an error that is 0.45 to 0.8 of the Jackson one.

- One sentence more in the guide, where it already names `"hodc"`
  ("Methods and accuracy" and "Post-processing"): with `hodc_order=1`
  the kernel is the Lorentzian of `delta`. The default stays Jackson.
- It gets a name of its own, `kernel="lorentzian"`, as an alias, and the
  guide names that.
- It becomes the default kernel of `submode="KPM"`. This changes every
  KPM curve and needs an entry in `docs/numerical_changes.md`.

**3. The bond dimension of plain KPM.** On 24 sites each doubling of the
bond dimension from 16 to 128 takes the error from 0.13 to 1.3e-2 to
1.9e-3 to 1e-4, and at each of these accuracies plain KPM is the fastest
of the routes measured. It is the bond dimension of the Chebyshev
vectors that counts. With `kpmmaxm=64` and the ground state at `maxm` 16
and 32 the error is 2.0e-3 with the Jackson kernel and 8e-4 to 9e-4 with
`hodc_order=1`, in 10 and 21 s, the same as with `maxm=64`.

- `kpmmaxm` stays `maxm`, the pick of 2026-12-06, and the warning of the
  doubling check names it. The guide says that `kpmmaxm` above `maxm` is
  the cheap way to an accurate KPM curve.
- `kpmmaxm` is twice `maxm` by default. This reopens that pick.
- `kpmmaxm` is four times `maxm` by default. This reopens that pick too.

**4. What happens to `kpm_energy_truncate`.**

- It stays as it is, experimental, with the observation of this note
  (2.3e-2 off at `maxm=32` with 4e-6 of the weight outside the window
  $0.45\,W$, not diagnosed) added to
  `docs/known_issue_kpm_energy_truncation_window.md`.
- It is removed, with an entry in `docs/numerical_changes.md`. At the
  same line shape it was never more accurate than plain KPM by more than
  1.9 times in these runs, and it is 3 to 14 times slower.
- It is replaced by this method (only with the second option of
  decision 1).

The last three only matter if the method is built.

**5. The margin.**

- $a=0.9$, fixed: at the bound in every run, 2.3 as the largest growth
  of an error.
- $a=0.95$, fixed: the width at $\omega=0$ is 0.68 of the one at
  $a=0.9$, and the error at $\tau=1$ is 3.6e-3 to 6.2e-3 where $a=0.9$
  gives 5e-4 to 1.1e-3.
- $a$ from the energy variance of the ground state and from $\tau$: the
  smallest margin that is safe, and one more number to trust.

**6. The step $\tau$.**

- From the frequencies asked for: $\tau=1.6/\max(\texttt{es})$, with
  no keyword.
- A keyword `kpm_tau` that the caller must give.
- A fixed value in units of the energy scale of $H$.

**7. Frequencies that $n$ does not resolve.**

- The broadening grows there, $\delta(\omega)$ from the decay of the
  coefficients, with one warning that names the energy where it starts.
- More moments are computed until every frequency is resolved, up to a
  cap. The cost grows exponentially with $\tau\omega$.
- The curve is returned as it is, with its ringing, and a warning.
