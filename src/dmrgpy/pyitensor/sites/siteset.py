"""SiteX: mirrors mpscpp3/get_sites.h's SpinX(std::vector<int> site_types)
constructor -- a SiteSet built directly from in-memory per-site type codes,
with no file I/O, using the exact same type-code convention as
manybodychain.py's callers (see get_sites.h's comment and CLAUDE.md):
2=spin-1/2, 0=spinless fermion, 1=spinful fermion (Hubbard), 3=spin-1,
4=spin-3/2, 5=spin-2, 6=spin-5/2, -1=Z2, -2=Z3, -3=Z4. Boson is a *range* of
codes, 102..199 (code = 100+dim, dim being the requested local Hilbert
space dimension -- see bosonchain.Bosonic_Chain's "maxnb"), routed to
boson.get_boson_site(dim) below instead of a single dict entry -- the
same generalization mpscpp3/get_sites.h applies to BosonFourSite.
"""

from ..index import Index
from ..tensor import ITensor
from .boson import BosonFourSite, get_boson_site
from .fermion import ElectronSite, FermionSite
from .parafermion import Z2Site, Z3Site, Z4Site
from .spin import SpinFiveHalfSite, SpinHalfSite, SpinOneSite, SpinThreeHalfSite, SpinTwoSite

TYPE_CODE_TO_SITE = {
    2: SpinHalfSite,
    0: FermionSite,
    1: ElectronSite,
    3: SpinOneSite,
    4: SpinThreeHalfSite,
    5: SpinTwoSite,
    6: SpinFiveHalfSite,
    104: BosonFourSite,
    -1: Z2Site,
    -2: Z3Site,
    -3: Z4Site,
}


def _site_class(type_code):
    if 100 < type_code < 200:
        return get_boson_site(type_code - 100)
    try:
        return TYPE_CODE_TO_SITE[type_code]
    except KeyError as e:
        raise ValueError("SiteX cannot build a site of type code {}".format(e.args[0]))


def site_qn_names(type_code):
    """The conserved quantities a site-type code can carry -- the
    pyitensor counterpart of mpscpp3/get_sites.h's site_qn_names(), reading
    the per-site-type charge tables instead of duplicating them. Only the
    ones of _QN: the charges by name are in modular_qn_names(), and the
    parafermion sites have no other."""
    return _site_class(type_code).qn_names()


# the charges by name of a mode with a spin label: an up electron counts as
# one excitation, as on ElectronSite
LABELLED = {"Pb": 2, "Ps": 2, "Nexc": 0}


def modular_qn_names(site_types, spins=None):
    """{name: n} of the charges by name that the sites carry (base.py), n=0
    for one that adds up: Pf on fermion sites, T on the clock sites, Ps on
    spins and spinful electrons, and next to bosons Pb and Nexc. `spins` are
    the labels of offered_qn_names. A name whose modulus is not the same on
    all of them is no charge of the chain. Without a boson Pb is Ps, and on
    a chain of one kind of sites Nexc is Nb, or follows from Sz."""
    found = {}
    for t in set(site_types):
        t = _site_class(t)
        for name in t.modular_names():
            found.setdefault(name, set()).add(t.modulus(name))
    if any(spins or ()):
        for name, n in LABELLED.items():
            found.setdefault(name, set()).add(n)
    if not any(100 < t < 200 for t in site_types):
        found.pop("Pb", None)
    if len({100 < t < 200 for t in site_types}) < 2:
        found.pop("Nexc", None)
    return {k: v.pop() for k, v in sorted(found.items()) if len(v) == 1}


def modular_names_of_site(type_code, spin=0):
    """The names of the charges by name that one site can carry"""
    names = _site_class(type_code).modular_names()
    return tuple(sorted(names + tuple(LABELLED))) if spin else names


def wrap(charge, moduli):
    """A charge tuple with its entries of modulus n reduced to 0..n-1;
    a modulus 0 leaves an additive entry as it is"""
    if not any(moduli):
        return charge
    return tuple(c % m if m else c for c, m in zip(charge, moduli))


class KeyModulus:
    """The modulus of packed charges (integer keys in mixed radix) of which
    several are defined modulo n: key % KeyModulus reduces each of them, for
    an integer or an array, as key % (stride*n) does when the only one is
    the last digit. digits is a list of (base, n) from the first digit, n=0
    for a charge that adds up; a key is read with digits between -base//2
    and base//2, so sums and differences of a few keys are read back."""
    # ndarray % self goes to __rmod__ and not element by element
    __array_ufunc__ = None

    def __init__(self, digits):
        self.digits = tuple((int(b), int(n)) for b, n in digits)

    def __eq__(self, other):
        return isinstance(other, KeyModulus) and self.digits == other.digits

    def __hash__(self):
        return hash(self.digits)

    def __rmod__(self, key):
        out, stride = 0, 1
        for base, n in self.digits:
            h = base//2
            x = (key + h) % base - h
            key = (key - x)//base
            out = out + stride*(x % n if n else x)
            stride *= base
        return out


def key_modulus(digits):
    """The modulus of the keys with these (base, n): 0 when every charge adds
    up, an integer when the one defined modulo n is the last digit, and a
    KeyModulus otherwise"""
    digits = [(int(b), int(n)) for b, n in digits]
    if not any(n for _, n in digits):
        return 0
    if any(n for _, n in digits[:-1]):
        return KeyModulus(digits)
    stride = 1
    for b, _ in digits[:-1]:
        stride *= b
    return stride*digits[-1][1]


def offered_qn_names(site_types, spins=None):
    """Per site, the conserved quantities it can carry: those of its type
    code, and Sz on a spinless fermion mode with a spin label. `spins` is
    None, or one entry per site: +1 for a mode that holds an up electron,
    -1 for a down one, 0 for a site with no label
    (Many_Body_Chain._site_spins)."""
    spins = _checked_spins(site_types, spins)
    return [tuple(sorted(set(site_qn_names(c)) | ({"Sz"} if s else set())))
            for c, s in zip(site_types, spins)]


def _checked_spins(site_types, spins):
    if spins is None:
        return (0,)*len(site_types)
    spins = tuple(int(s) for s in spins)
    if len(spins) != len(site_types):
        raise ValueError("SiteX: %d spin labels for %d sites"
                         % (len(spins), len(site_types)))
    for c, s in zip(site_types, spins):
        if s not in (-1, 0, 1) or (s != 0 and c != 0):
            raise ValueError("SiteX: a spin label is +1 or -1 and belongs to "
                             "a spinless fermion mode, got %r on a site of "
                             "type code %s" % (s, c))
    return spins


class SiteX:
    """The site set. `conserved`, when given, is the set of quantum-number
    names the caller wants conserved (conserved-sector mode, see
    sector.py): every site index is then built carrying a charge grading
    for exactly those of its own quantities that appear in it, and the
    whole site set gets fresh Index identities -- so a wavefunction built
    in a sector cannot be silently contracted against an operator built
    outside one. Mirrors mpscpp3/get_sites.h's SpinX(site_types,conserved),
    including its rule that a site type contributing none of the requested
    quantities is an error rather than a silently ungraded site.

    `spins` gives spinless fermion modes a spin (offered_qn_names): an
    occupied mode then carries Sz = +1 or -1 in 2*Sz units. It changes the
    charges only, never the site types and their operators, so an ungraded
    site set is the same with and without it.
    """

    def __init__(self, site_types, conserved=None, spins=None):
        self._types = [_site_class(t) for t in site_types]
        self._codes = tuple(site_types)
        self._spins = _checked_spins(self._codes, spins)
        self._own = offered_qn_names(self._codes, self._spins)
        self._modular = modular_qn_names(self._codes, self._spins)
        for name in conserved or ():
            if name not in self._modular and \
                    not any(name in own for own in self._own):
                raise ValueError(
                    "set_conserved_sector: no site in this chain carries the "
                    "quantum number %s (this chain offers %s)"
                    % (name, ", ".join(sorted(set(sum(self._own, ()))
                                              | set(self._modular)))
                       or "none at all"))
        self._conserved = None if not conserved else tuple(sorted(conserved))
        self._indices = [Index(t.dim, tags="Site,n={}".format(i + 1),
                                qnnames=self._names_at(i + 1),
                                qn=self._charges_at(i + 1))
                          for i, t in enumerate(self._types)]

    def _names_at(self, i):
        """Which of site i's own quantum numbers this site set grades it
        by: the intersection of the request with what the site type
        offers, or None outside sector mode."""
        if self._conserved is None:
            return None
        own = self._own[i - 1] + modular_names_of_site(
            self._codes[i - 1], self._spins[i - 1])
        names = tuple(n for n in self._conserved if n in own)
        code = self._codes[i - 1]
        if not names and (2 <= code <= 6 or 100 < code < 200):
            # a spin or a boson next to sites that carry the charge: zero in
            # every state
            return tuple(self._conserved)
        if not names:
            raise ValueError(
                "SiteX: site %d (type code %s) conserves none of %s -- it "
                "offers %s. A site set mixing graded and ungraded sites is "
                "not something conserved-sector mode supports."
                % (i, self._codes[i - 1], ", ".join(self._conserved),
                   ", ".join(own) if own else "no quantum numbers at all"))
        return names

    def _charges_at(self, i):
        names = self._names_at(i)
        if names is None:
            return None
        return tuple(self.state_charge(i, st, names)
                      for st in range(1, self._types[i - 1].dim + 1))

    def conserved(self):
        """The quantum numbers this site set is graded by (a tuple), or
        None if it is an ordinary dense site set."""
        return self._conserved

    def site_codes(self):
        return self._codes

    def site_spins(self):
        """The spin label of every site, 0 where it has none."""
        return self._spins

    @property
    def modular(self):
        """The charges by name of this site set, {name: modulus}, 0 for one
        that adds up"""
        return self._modular

    def offered(self):
        """Per site, the quantities it can carry (offered_qn_names)."""
        return self._own

    def qn_names(self, i):
        """The quantum numbers site i is graded by, or None."""
        return self._indices[i - 1].qnnames

    def state_charge(self, i, st, names):
        """The charge of (1-based) basis state `st` of site i, as one
        integer per name in `names` -- 0 for a quantity this site type
        doesn't carry, exactly as adding a spin site's Sz to a spinless
        fermion site's (absent) Sz would. Mirrors chain_session.h's
        state_charge()."""
        t, s = self._types[i - 1], self._spins[i - 1]
        return tuple(s*(st - 1) if s and n == "Sz"  # Emp, Occ
                      else (s > 0)*(st - 1) if s and n in LABELLED
                      else int(t.charges(n)[st - 1])
                      if n in t._QN or n in t._MODQN else 0
                      for n in names)

    def moduli(self, names):
        """One entry per name: n for a charge defined modulo n, 0 for an
        additive one. The charges of several sites add up modulo it
        (wrap)."""
        return tuple(self._modular.get(n, 0) for n in names)

    def length(self):
        return len(self._types)

    N = length

    def si(self, i):
        """1-based physical Index at site i."""
        return self._indices[i - 1]

    def site_type(self, i):
        return self._types[i - 1]

    def dim(self, i):
        return self._types[i - 1].dim

    def state_index(self, i, name):
        """1-based basis-state index of a named state at site i."""
        return self._types[i - 1].state(name)

    def op(self, opname, i, args=None):
        """The (unprimed=in, primed=out) ITensor for `opname` at (1-based)
        site i -- mirrors SiteSet::op()/siteset.h."""
        s = self.si(i)
        mat = self._types[i - 1].matrix(opname)
        return ITensor((s, s.prime(1)), mat)
