"""Nuclear data for the SOLARIS tools: the mass table and IAEA excited levels.

    import nucdata
    mt = nucdata.MassTable()                      # cleopatra/mass20.txt (AME2020)
    A, Z = mt.lookup("32Si")                      # same names as cleopatra/ClassIsotope.h; None if unknown
    mt.name(33, 14)                               # "33Si"   (1H/2H/3H/4He -> "p"/"d"/"t"/"a")
    levels = nucdata.iaea_levels(33, 14, mt, cache="working/iaea")   # IAEA LiveChart levels, cached

Standard library only. The mass-table rules mirror ClassIsotope.h so the C++ and Python tools agree on
which isotope names exist. Replaces cleopatra/nuclear_data.py and the WebSimHelper Python helpers
(getEx.py, isotopeLib.py; all removed) for the level lookup (greatPlan.md S1).
"""
import csv
import io
import json
import os
import socket
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path

__all__ = ["MassTable", "Level", "iaea_levels", "filter_levels", "IAEAError", "cache_dir"]

_HERE = Path(__file__).resolve().parent


class MassTable:
    """AME mass table in the fixed-width format ClassIsotope.h reads.

    Rules kept identical to ClassIsotope.h:
      - lines 37 .. 3594 (1-based) hold the data; Z in columns [10,15), A in [15,20), symbol in [20,22)
      - names: "p", "d", "t", "a" mean 1H, 2H, 3H, 4He; "n" is the neutron; otherwise "<A><Symbol>"
        (the symbol is what follows the last digit, case-sensitive, e.g. "32Si", "3He")
      - the canonical name of (A, Z) is A + symbol, with 1H/2H/3H/4He written p/d/t/a
    """

    FIRST_LINE, LAST_LINE = 37, 3594

    def __init__(self, path=None):
        self.path = Path(path) if path else self.find()
        self.by_az = {}        # (A, Z) -> symbol
        self.by_asym = {}      # (A, symbol) -> Z
        self.bea = {}          # (A, Z) -> binding energy per nucleon [keV], columns [54,65)
        with open(self.path, encoding="latin-1") as f:
            for n, line in enumerate(f, start=1):
                if n < self.FIRST_LINE:
                    continue
                if n > self.LAST_LINE:
                    break
                try:
                    Z = int(line[10:15])
                    A = int(line[15:20])
                except ValueError:
                    continue
                sym = line[20:22].strip()
                self.by_az[(A, Z)] = sym
                try:
                    self.bea[(A, Z)] = float(line[54:65].replace("#", ""))
                except ValueError:
                    pass
                self.by_asym[(A, sym)] = Z

    @staticmethod
    def find():
        """$SOLARISANADIR/cleopatra/mass20.txt, else next to this file, else ../cleopatra (as ClassConfig.h)."""
        candidates = []
        ana = os.environ.get("SOLARISANADIR")
        if ana:
            candidates.append(Path(ana) / "cleopatra" / "mass20.txt")
        candidates.append(_HERE.parent / "cleopatra" / "mass20.txt")
        candidates.append(Path("../cleopatra/mass20.txt"))
        for c in candidates:
            if c.is_file():
                return c
        raise FileNotFoundError("cannot find the mass table mass20.txt; tried: " + ", ".join(map(str, candidates)))

    def lookup(self, name):
        """(A, Z) for an isotope name, or None if the mass table does not have it."""
        if name == "n":
            return (1, 0) if (1, 0) in self.by_az else None
        name = {"p": "1H", "d": "2H", "t": "3H", "a": "4He"}.get(name, name)
        last_digit = -1
        for i, ch in enumerate(name):
            if ch.isdigit():
                last_digit = i
        if last_digit < 0:
            return None
        try:
            A = int(name[:last_digit + 1])
        except ValueError:
            return None
        sym = name[last_digit + 1:]
        Z = self.by_asym.get((A, sym))
        return None if Z is None else (A, Z)

    def has(self, A, Z):
        return (A, Z) in self.by_az

    # constants of cleopatra/constant.h, so masses equal ClassIsotope.h's to the last digit
    _C_SI, _E_SI = 299792458.0, 1.602176487e-19
    MP = 1.672621637e-27 * _C_SI ** 2 / _E_SI / 1e6     # proton mass [MeV]
    MN = 1.67492729e-27 * _C_SI ** 2 / _E_SI / 1e6      # neutron mass [MeV]

    def mass(self, A, Z):
        """Nuclear mass [MeV] as ClassIsotope.h: Z mp + N mn - BEA A (no electrons); None if unknown."""
        if (A, Z) == (1, 0):
            return self.MN
        bea = self.bea.get((A, Z))
        if bea is None:
            return None
        return Z * self.MP + (A - Z) * self.MN - bea / 1000 * A

    def symbol(self, Z):
        for (a, z), s in self.by_az.items():
            if z == Z:
                return s
        return None

    def name(self, A, Z):
        """Canonical name, as TransferReaction prints it: "33Si", "d", "3He", ..."""
        sym = self.by_az.get((A, Z))
        if sym is None:
            return None
        n = f"{A}{sym}"
        return {"1H": "p", "2H": "d", "3H": "t", "4He": "a"}.get(n, n)


class Level:
    """One level from IAEA: energy in keV, Jpi as IAEA writes it (e.g. "5/2+", "(3/2)+", "1/2- 3/2-")."""

    def __init__(self, energy_keV, jp, unc_keV=""):
        self.energy_keV = energy_keV
        self.jp = jp
        self.unc_keV = unc_keV

    @property
    def Ex(self):
        return self.energy_keV / 1000.0

    @property
    def firm(self):
        """A firm (not tentative) assignment: no parentheses (the rule the old C++ parser used)."""
        return bool(self.jp) and "(" not in self.jp and ")" not in self.jp

    def __repr__(self):
        return f"Level({self.energy_keV} keV, {self.jp!r})"


def filter_levels(levels, flt, maxEx_MeV):
    """Levels with Ex <= maxEx that pass the filter:
       "+"     firm positive parity       "+all"  positive parity, firm or tentative
       "-"     firm negative parity       "-all"  negative parity, firm or tentative
       "known" any firm assignment        "all"   every level, even without Jpi
    """
    out = []
    for lv in levels:
        if lv.Ex > maxEx_MeV:
            continue
        jp = lv.jp
        ok = {"+": lv.firm and "+" in jp,
              "-": lv.firm and "-" in jp,
              "known": lv.firm,
              "+all": "+" in jp,
              "-all": "-" in jp,
              "all": True}[flt]
        if ok:
            out.append(lv)
    return out


class IAEAError(RuntimeError):
    pass


LIVECHART = "https://nds.iaea.org/relnsd/v0/data?fields=levels&nuclides="
USER_AGENT = "SOLARIS-analysis-tools/1.0"   # generic client name; LiveChart refuses requests without one


def cache_dir(config_path=None):
    """Where IAEA answers are kept: $SOLARIS_IAEA_CACHE if set, else an "iaea" folder next to the config
    file (working/config.jsonc -> working/iaea, so the cache travels with the experiment branch), else
    $SOLARISANADIR/working/iaea."""
    d = os.environ.get("SOLARIS_IAEA_CACHE")
    if d:
        return Path(d)
    if config_path is not None:
        return Path(config_path).resolve().parent / "iaea"
    ana = os.environ.get("SOLARISANADIR")
    return (Path(ana) if ana else _HERE.parent) / "working" / "iaea"


# IAEA LiveChart limits frequent requests: after a burst it stops answering this machine for a few
# minutes (connections time out). So requests are spaced, and after a timeout (or HTTP 429 / 503) IAEA is
# left alone for BACKOFF_S. The back-off is kept in <cache>/.iaea_backoff.json too, so a second program
# (Solaris levels while SolSim runs) honours it.
MIN_INTERVAL_S = 3.0
BACKOFF_S = 300.0
TIMEOUT_S = 10.0
_lock = threading.Lock()
_state = {"last": 0.0, "blocked_until": 0.0}


def _backoff_file(cache):
    return Path(cache) / ".iaea_backoff.json"


def _blocked_until(cache):
    t = _state["blocked_until"]
    try:
        t = max(t, float(json.loads(_backoff_file(cache).read_text())["blocked_until"]))
    except (OSError, ValueError, KeyError, TypeError):
        pass
    return t


def _set_backoff(cache):
    _state["blocked_until"] = time.time() + BACKOFF_S
    try:
        Path(cache).mkdir(parents=True, exist_ok=True)
        _backoff_file(cache).write_text(json.dumps({"blocked_until": _state["blocked_until"]}))
    except OSError:
        pass


def _clear_backoff(cache):
    _state["blocked_until"] = 0.0
    try:
        _backoff_file(cache).unlink()
    except OSError:
        pass


def _fetch(nuclide, cache, timeout):
    """One request to LiveChart, spaced and backed off (see above)."""
    with _lock:                                        # one request at a time, MIN_INTERVAL_S apart
        wait = _blocked_until(cache) - time.time()
        if wait > 0:
            raise IAEAError(f"{nuclide}: not in the cache, and IAEA LiveChart did not answer a moment ago (it limits "
                            f"frequent requests); not asking again for {wait / 60:.0f} more minute(s). Try again then.")
        gap = _state["last"] + MIN_INTERVAL_S - time.time()
        if gap > 0:
            time.sleep(gap)
        _state["last"] = time.time()
        req = urllib.request.Request(LIVECHART + nuclide, headers={"User-Agent": USER_AGENT})
        try:
            text = urllib.request.urlopen(req, timeout=timeout).read().decode("utf-8")
        except urllib.error.HTTPError as e:
            if e.code in (429, 503):
                _set_backoff(cache)
                raise IAEAError(f"{nuclide}: IAEA LiveChart is limiting requests (HTTP {e.code}); try again in "
                                f"{BACKOFF_S / 60:.0f} minutes") from None
            raise IAEAError(f"{nuclide}: IAEA LiveChart answered HTTP {e.code}") from None
        except (urllib.error.URLError, OSError) as e:
            reason = getattr(e, "reason", e)
            timed_out = isinstance(reason, (socket.timeout, TimeoutError)) or "timed out" in str(reason)
            proxy = os.environ.get("https_proxy") or os.environ.get("HTTPS_PROXY")
            if timed_out:
                _set_backoff(cache)
                raise IAEAError(f"{nuclide}: IAEA LiveChart did not answer within {timeout:g} s (it limits frequent "
                                f"requests); try again in {BACKOFF_S / 60:.0f} minutes") from None
            hint = (f" (through the proxy {proxy}: is it running?)" if proxy else
                    " (no network? behind a proxy, set https_proxy)")
            raise IAEAError(f"{nuclide}: cannot reach IAEA LiveChart: {reason}{hint}") from None
        _clear_backoff(cache)
        return text


def iaea_levels(A, Z, mt, refresh=False, offline=False, timeout=TIMEOUT_S, cache=None, info=None):
    """All levels of (A, Z) from IAEA LiveChart, as a list of Level, sorted by energy.

    The cache is read FIRST: <cache>/levels_<A><sym>.csv (cache defaults to cache_dir()). IAEA is only
    contacted when that file is missing, or with refresh=True; offline=True never touches the network.
    An http(s)_proxy in the environment is used. Requests are spaced and backed off, since LiveChart
    limits frequent requests (_fetch). If info is a dict, it gets "path" (the cache file) and
    "fetched" (True if it came from IAEA this time). Levels with an energy shift (energies relative to
    an unknown level, "X+...") are left out, since their Ex is not known.
    """
    sym = mt.symbol(Z)
    if sym is None:
        raise IAEAError(f"no element with Z = {Z} in the mass table")
    nuclide = f"{A}{sym}".lower()
    path = Path(cache or cache_dir()) / f"levels_{nuclide}.csv"
    if info is not None:
        info["path"], info["fetched"] = path, False

    if path.is_file() and not refresh:
        text = path.read_text(encoding="utf-8")
    elif offline:
        raise IAEAError(f"{nuclide}: not in the cache ({path}) and --offline was given")
    else:
        text = _fetch(nuclide, Path(cache or cache_dir()), timeout)
        if not text.strip() or not text.lstrip().startswith("z,"):
            raise IAEAError(f"{nuclide}: unexpected answer from IAEA LiveChart: {text[:120]!r}")
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".tmp")
        tmp.write_text(text, encoding="utf-8")
        tmp.replace(path)
        if info is not None:
            info["fetched"] = True

    levels = []
    for row in csv.DictReader(io.StringIO(text)):
        if (row.get("energy_shift") or "").strip():
            continue
        try:
            e = float(row["energy"])
        except (KeyError, ValueError):
            continue
        levels.append(Level(e, (row.get("jp") or "").strip(), (row.get("unc_e") or "").strip()))
    levels.sort(key=lambda lv: lv.energy_keV)
    return levels


def separation_energies(A, Z, mt=None):
    """{"Sn", "Sp", "S2n", "Sa": MeV} of nucleus (A, Z), as ClassIsotope.h CalSp / CalSp2; a key is left
    out when a neighbour is not in the mass table."""
    mt = mt or MassTable()
    out = {}
    if not mt.has(A, Z):
        return out
    for label, dA, dZ, add in [("Sn", 1, 0, mt.MN), ("Sp", 1, 1, mt.MP), ("S2n", 2, 0, 2 * mt.MN), ("Sa", 4, 2, None)]:
        if mt.has(A - dA, Z - dZ) and (add is not None or mt.has(4, 2)):
            out[label] = mt.mass(A - dA, Z - dZ) + (add if add is not None else mt.mass(4, 2)) - mt.mass(A, Z)
    return out


def particle_threshold(A, Z, mt=None):
    """The lowest particle-emission threshold min(Sn, Sp, Sa) in MeV (inf when none is known): a state
    below it is bound, so its natural width is 0."""
    S = separation_energies(A, Z, mt)
    v = [S[k] for k in ("Sn", "Sp", "Sa") if k in S]
    return min(v) if v else float("inf")
