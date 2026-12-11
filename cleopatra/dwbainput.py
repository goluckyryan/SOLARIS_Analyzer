"""The Ptolemy DWBA input (cleopatra/InFileCreator.h) as data, and how its channels match config.jsonc.

    import dwbainput
    chans = dwbainput.channels_from_text(Path("working/DWBA").read_text(), mt)     # or channels_from_root
    m = dwbainput.match(cfg, chans)          # config.jsonc levels <-> DWBA channels (greatPlan.md S6b)
    print(dwbainput.format_match(m))

The levels of config.jsonc decide what is simulated; DWBA gives the thetaCM distribution and the
cross-section of the levels it has a channel for (same reaction, |dEx| <= 1 keV). SimTransfer applies
the same rule; this module finds what needs a decision before a run. Standard library only (reading
a DWBA.root uses uproot when it is installed).
"""
import re
from pathlib import Path

_HERE = Path(__file__).resolve().parent
TOL = 0.0011          # MeV: the same level (1 keV, as SimTransfer and configedit.write_levels)
ELAB_TOL = 0.005      # MeV/u: DWBA ELab vs the config beam energy


# ---------------------------------------------------------------- DWBA channel lines
# One line of the DWBA input per channel, read by cleopatra/InFileCreator.h (whitespace separated):
#   reaction  gs-spin  orbital  spin-pi(Ex)  Ex  ELab  potentials  [additional]   [#comment]
#   32Si(d,p)33Si  0  0d3/2  3/2+  0.000  8.8MeV/u  AK
# Lines starting with "#" are comments. potentials: one letter for the incoming channel, one for the
# outgoing; additional: the deformation length beta of an inelastic channel.
CH_COLS = ["reaction", "gs-spin", "orbital", "spin-π (Ex)", "Ex [MeV]", "ELab", "in potential", "out potential", "additional"]
POT_CODES = "AHBDLQZKVMGPxlpcthbsafXY"          # potentials.h IsPotentialImplemented
_POT_GUESS = {"d": "A", "p": "K", "t": "l", "3He": "x", "a": "s"}


def potential_refs():
    """{code: reference} of the implemented optical potentials, from potentials.h potentialRef()."""
    out = {}
    try:
        text = (_HERE / "potentials.h").read_text(errors="replace")
        for m in re.finditer(r'if\(\s*name\s*==\s*"(\w)"\s*\)\s*\{\s*return\s*"([^"]*)"', text):
            out.setdefault(m.group(1), m.group(2))
    except OSError:
        pass
    return {c: out.get(c, "") for c in POT_CODES}


def is_channel_line(line):
    """As InFileCreator: not starting with "#", at least 5 characters, not blank."""
    return not line.startswith("#") and len(line) >= 5 and line.strip() != ""


def parse_channel(line):
    """A DWBA channel line -> dict with the CH_COLS keys (+ "comment"); missing fields are ""."""
    code, _, comment = line.partition("#")
    t = code.split()
    t += [""] * (8 - len(t))
    pot = t[6]
    return {"reaction": t[0], "gs-spin": t[1], "orbital": t[2], "spin-π (Ex)": t[3], "Ex [MeV]": t[4], "ELab": t[5],
            "in potential": pot[:1], "out potential": pot[1:2], "additional": " ".join(t[7:]).strip(),
            "comment": comment.strip()}


def format_channel(ch):
    pot = ch["in potential"] + ch["out potential"]
    s = (f'{ch["reaction"]:<18s} {ch["gs-spin"]:<8s} {ch["orbital"]:<8s} {ch["spin-π (Ex)"]:<12s} '
         f'{ch["Ex [MeV]"]:<7s} {ch["ELab"]:<11s} {pot:<9s} {ch["additional"]:<8s}')
    if ch.get("comment"):
        s += " #" + ch["comment"]
    return s.rstrip()


def channels_of(text):
    return [parse_channel(l) for l in text.split("\n") if is_channel_line(l)]


def write_channels(text, channels):
    """The DWBA text with its channel lines replaced by these channels (at the place of the first old
    one, else at the end); comment and header lines stay as written."""
    lines = text.split("\n")
    idx = [i for i, l in enumerate(lines) if is_channel_line(l)]
    new = [format_channel(c) for c in channels]
    if idx:
        keep = [l for i, l in enumerate(lines) if i not in set(idx)]
        at = idx[0] - sum(1 for i in idx if i < idx[0])
        lines = keep[:at] + new + keep[at:]
    else:
        while lines and lines[-1] == "":
            lines.pop()
        lines += new + [""]
    out = "\n".join(lines)
    return out if out.endswith("\n") else out + "\n"


def check_channel(ch, mt):
    """{column: problem} for one channel, with the rules InFileCreator applies."""
    bad = {}
    m = re.fullmatch(r"(\w+)\((\w+),(\w+)\)(\w+)", ch["reaction"])
    if not m:
        bad["reaction"] = 'must look like 32Si(d,p)33Si'
    else:
        az = [mt.lookup(x) for x in m.groups()]
        names = [x for x, a in zip(m.groups(), az) if a is None or not mt.has(*a)]
        if names:
            bad["reaction"] = "not in the mass table: " + ", ".join(names)
        else:
            (A1, Z1), (a1, z1), (b1, zb), (B1, ZB) = az
            if A1 + a1 != b1 + B1 or Z1 + z1 != zb + ZB:
                bad["reaction"] = "A and Z do not add up: heavy = beam + target − light"
            elif not (a1 <= 4 and z1 <= 2 and b1 <= 4 and zb <= 2):
                bad["reaction"] = "InFileCreator supports light particles with A ≤ 4 only"
            elif a1 == b1 and z1 != zb:
                bad["reaction"] = "charge exchange is not supported"
            elif abs(a1 - b1) >= 3:
                bad["reaction"] = "3-nucleon transfer is not supported"
    if not re.fullmatch(r"\d+(/2)?", ch["gs-spin"]):
        bad["gs-spin"] = "a spin: 0, 1, 3/2, ..."
    if not ch["orbital"] or ch["orbital"] == "?":
        bad["orbital"] = "e.g. 0d5/2, 1s1/2 (transfer), none (elastic), 1L=0 (two-nucleon)"
    if not re.fullmatch(r"\d+(/2)?[+-]", ch["spin-π (Ex)"]):
        bad["spin-π (Ex)"] = "spin and parity: 5/2+, 0+, ..."
    try:
        if float(ch["Ex [MeV]"]) < 0:
            raise ValueError
    except ValueError:
        bad["Ex [MeV]"] = "a number >= 0"
    if not re.fullmatch(r"\d+(\.\d*)?(MeV/u|MeV)", ch["ELab"]):
        bad["ELab"] = "e.g. 8.8MeV/u or 70MeV"
    if ch["in potential"] not in POT_CODES or not ch["in potential"]:
        bad["in potential"] = "a potential code"
    transfer = not (m and m.group(2) == m.group(3))
    if transfer and (not ch["out potential"] or ch["out potential"] not in POT_CODES):
        bad["out potential"] = "a transfer channel needs an outgoing potential"
    if ch["additional"]:
        try:
            float(ch["additional"])
        except ValueError:
            bad["additional"] = "a number (beta of an inelastic channel) or empty"
    if not any(k in bad for k in ("gs-spin", "orbital", "spin-π (Ex)")):
        why = spin_mismatch(ch, mt, m)
        if why:
            bad["spin-π (Ex)"] = why
    return bad


_L_OF = {"s": 0, "p": 1, "d": 2, "f": 3, "g": 4, "h": 5, "i": 6, "j": 7, "k": 8}


def _twice(spin):
    """'5/2' -> 5, '3' -> 6 (twice the spin, an int)."""
    return int(spin[:-2]) if spin.endswith("/2") else 2 * int(spin)


def spin_mismatch(ch, mt, m):
    """Why spin-pi (Ex) cannot come from gs-spin coupled with the transferred orbital, or "".
    Single nucleon "0d5/2": J in |J_A - j| .. J_A + j; two nucleons "1L=0": J in |J_A - L| .. J_A + L.
    Parity (-1)^l is checked only when the gs is surely 0+ (gs-spin 0 and nucleus A even-even), since
    the DWBA line gives no gs parity. "none" (elastic, inelastic): nothing to check."""
    orb = ch["orbital"]
    one = re.fullmatch(r"\d+([spdfghijk])(\d+/2)", orb)
    two = re.fullmatch(r"\d+L=(\d+)", orb)
    if one:
        l, j2 = _L_OF[one.group(1)], _twice(one.group(2))
        if abs(j2 - 2 * l) != 1:
            return f"orbital {orb}: j must be l ± 1/2"
        what = f"j = {one.group(2)}"
    elif two:
        l = int(two.group(1))
        j2 = 2 * l
        what = f"L = {l}"
    else:
        return ""                                    # "none" or another form: not checked
    ja2 = _twice(ch["gs-spin"])
    jf, par = ch["spin-π (Ex)"][:-1], ch["spin-π (Ex)"][-1]
    jf2 = _twice(jf)
    lo, hi = abs(ja2 - j2), ja2 + j2
    allowed = list(range(lo, hi + 1, 2))
    if jf2 not in allowed:
        show = ", ".join((f"{a // 2}" if a % 2 == 0 else f"{a}/2") for a in allowed)
        return f"{ch['gs-spin']} ⊗ {what} gives J = {show}, not {jf}"
    if ch["gs-spin"] == "0" and m:
        az = mt.lookup(m.group(1))
        if az and az[1] % 2 == 0 and (az[0] - az[1]) % 2 == 0:
            want = "+" if l % 2 == 0 else "-"
            if par != want:
                return f"{m.group(1)} gs is 0+ (even-even): l = {l} gives parity {want}, not {par}"
    return ""


# ---------------------------------------------------------------- channels for matching
class Channel:
    """One DWBA channel, as needed for matching. row: index among the channel lines of the DWBA input
    (None when read from a DWBA.root); xsec: mb (None before the calculation)."""
    def __init__(self, reaction, Ex, jp="", orbital="", elab_u=None, xsec=None, transfer=True, row=None, line=""):
        self.reaction, self.Ex, self.jp, self.orbital = reaction, Ex, jp, orbital
        self.elab_u, self.xsec, self.transfer, self.row, self.line = elab_u, xsec, transfer, row, line

    def label(self):
        s = f"{self.Ex:.3f}"
        if self.jp:
            s += f" {self.jp}"
        if self.orbital:
            s += f" {self.orbital}"
        return s

    def __repr__(self):
        return f"Channel({self.reaction}, {self.label()})"


_RX = re.compile(r"(\w+)\((\w+),(\w+)\)(\w+)")


def _is_transfer(reaction):
    m = _RX.fullmatch(reaction)
    return bool(m) and m.group(2) != m.group(3)


def channels_from_text(text, mt=None):
    """Channels of a DWBA input text (every channel line; ELab per nucleon of the projectile)."""
    out = []
    for row, ch in enumerate(channels_of(text)):
        try:
            ex = float(ch["Ex [MeV]"])
        except ValueError:
            continue
        elab = None
        m = re.fullmatch(r"(\d+(?:\.\d*)?)(MeV/u|MeV)", ch["ELab"])
        r = _RX.fullmatch(ch["reaction"])
        if m:
            elab = float(m.group(1))
            if m.group(2) == "MeV":
                a = mt.lookup(r.group(2)) if (mt and r) else None
                elab = elab / a[0] if a else None
        transfer = _is_transfer(ch["reaction"]) and ch["orbital"] != "none"
        out.append(Channel(ch["reaction"], ex, ch["spin-π (Ex)"], ch["orbital"], elab, None, transfer, row,
                           format_channel(ch)))
    return out


def channels_from_root(path, mt=None):
    """Channels of a DWBA.root (ExtractXSec / ExtractXSecFromText: ReactionList + ExList), with xsec.
    ReactionList lines: "30Si(d,p)31Si(1/2+ 0.000) ELAB= 20.000" (transfer), "32Si(d,p)33Si" (from a
    text table), "d + 32Si" (elastic)."""
    import uproot                                    # noqa: PLC0415 (optional dependency)
    f = uproot.open(str(path))
    rl = [str(x) for x in f["ReactionList"].member("fLines")]
    ex = [str(x) for x in f["ExList"].member("fLines")][1:]
    out = []
    for line, e in zip(rl, ex):
        if not e.strip() or e.startswith("/"):
            continue
        t = e.split()
        m = re.match(r"(\w+\((\w+),(\w+)\)\w+)\((\S+)\s+(\S+)\)\s*ELAB=\s*(\S+)", line)
        if m:
            reaction, jp = m.group(1), m.group(4)
            a = mt.lookup(m.group(2)) if mt else None
            elab = float(m.group(6)) / a[0] if a else None
            out.append(Channel(reaction, float(t[0]), jp, "", elab, float(t[1]), m.group(2) != m.group(3), None, line))
        elif _RX.fullmatch(line.strip()):              # ExtractXSecFromText: the bare reaction name
            out.append(Channel(line.strip(), float(t[0]), "", "", None, float(t[1]), _is_transfer(line.strip()), None, line))
        else:                                           # elastic: "d + 32Si"
            out.append(Channel(line.split(" ")[0], float(t[0]), "", "", None, float(t[1]), False, None, line))
    return out


# ---------------------------------------------------------------- the ptolemy input (<file>.in)
IN_TITLE = "$============================================"      # ExtractXSec's block marker (44 '=')


def in_path(src):
    src = Path(src)
    return src.with_name(src.name + ".in")


def _in_gen_file(src):
    """<file>.in.gen: the hash of what InFileCreator last wrote to <file>.in (hand-edit protection)."""
    src = Path(src)
    return src.with_name(src.name + ".in.gen")


def _in_hash(text):
    import hashlib
    return hashlib.sha1(text.replace("\r\n", "\n").rstrip("\n").encode()).hexdigest()


def record_in(src):
    """Remember <file>.in as InFileCreator's output (called right after InFileCreator)."""
    f = in_path(src)
    if f.is_file():
        _in_gen_file(src).write_text(_in_hash(f.read_text(errors="replace")) + "\n")


def in_state(src, text=None):
    """"none" (no <file>.in), "generated" (= what InFileCreator wrote, or no record of it: made before
    the protection existed) or "edited" (changed since InFileCreator wrote it). text: judge this text
    instead of the file (e.g. an editor with unsaved changes)."""
    f = in_path(src)
    if text is None:
        if not f.is_file():
            return "none"
        text = f.read_text(errors="replace")
    g = _in_gen_file(src)
    if not g.is_file():
        return "generated"
    return "generated" if g.read_text().strip() == _in_hash(text) else "edited"


def _in_blocks(text):
    """[(line number of the title, title, [lines])] of a ptolemy input; text before the first title is
    returned as block 0 with title None."""
    blocks, cur = [], (0, None, [])
    for k, ln in enumerate(text.split("\n"), 1):
        if ln.startswith(IN_TITLE):
            blocks.append(cur)
            cur = (k, ln[len(IN_TITLE):].strip(), [])
        else:
            cur[2].append(ln)
    blocks.append(cur)
    return blocks


_IN_REACTION = re.compile(r"REACTION:\s*(\w+\((\w+),(\w+)\)\w+)\((\S+)\s+(\S+)\)\s*ELAB=\s*(\S+)")


def in_angles(text):
    """(min, max, step) of the first anglemin= line, or None."""
    m = re.search(r"anglemin\s*=\s*([-\d.]+)\s+anglemax\s*=\s*([-\d.]+)\s+anglestep\s*=\s*([-\d.]+)", text)
    return tuple(float(x) for x in m.groups()) if m else None


def check_in(text):
    """(errors, warnings) of a ptolemy input before it runs, as ExtractXSec and the matching need it:
    every block starts with the title line (ExtractXSec reads Ex from "Ex=<Ex>(" there; a block without
    it shifts every later Ex), has a REACTION: (or, elastic, CHANNEL) line whose Ex agrees with the
    title, and an anglemin= line. Angles other than 0-180 deg: a warning (the simulation samples
    thetaCM over the whole range)."""
    errs, warns = [], []
    blocks = _in_blocks(text)
    head = [ln for ln in blocks[0][2] if ln.strip() and not ln.lstrip().startswith("$")]
    if head:
        errs.append(f"text before the first title line ({IN_TITLE[:12]}…): \"{head[0].strip()[:40]}\"; "
                    "every calculation must start with a title line")
    if len(blocks) == 1:
        errs.append("no calculation: no title line " + IN_TITLE[:12] + "…")
        return errs, warns
    for k, title, lines in blocks[1:]:
        body = "\n".join(lines)
        where = f"line {k}"
        rx = _IN_REACTION.search(body)
        if rx:
            mt_ = re.match(r"Ex=([\d.]+)\(", title)
            if not mt_:
                errs.append(f"{where}: the title has no \"Ex=<Ex>(\" (ExtractXSec reads the Ex there): {title[:50]}")
            elif abs(float(mt_.group(1)) - float(rx.group(5))) > TOL:
                errs.append(f"{where}: title Ex {mt_.group(1)} but REACTION Ex {rx.group(5)}")
        elif not re.search(r"^\s*CHANNEL\s", body, re.M):
            errs.append(f"{where}: no \"REACTION: …\" or \"CHANNEL …\" line in this calculation")
        ang = in_angles(body)
        if ang is None and rx:
            warns.append(f"{where}: no anglemin= line (ptolemy's default angles)")
        elif ang and (ang[0] > 0 or ang[1] < 180):
            warns.append(f"{where}: angles {ang[0]:g}–{ang[1]:g}°; the simulation needs 0–180°")
    if not re.search(r"^end\b", text, re.M):
        warns.append("no \"end\" line at the end of the input")
    return errs, warns


def channels_from_in(text, mt=None):
    """Channels of a ptolemy input (<file>.in, hand-edited or not): REACTION: lines (the names that go
    into DWBA.root's ReactionList) with the orbital from the title; elastic CHANNEL blocks as non-transfer."""
    out = []
    for k, title, lines in _in_blocks(text)[1:]:
        body = "\n".join(lines)
        rx = _IN_REACTION.search(body)
        if rx:
            a = mt.lookup(rx.group(2)) if mt else None
            elab = float(rx.group(6)) / a[0] if a else None
            orb = re.match(r"Ex=[\d.]+\(([^)|+]*)\)", title)
            out.append(Channel(rx.group(1), float(rx.group(5)), rx.group(4), orb.group(1) if orb else "", elab, None,
                               rx.group(2) != rx.group(3), None, rx.group(0)[len("REACTION:"):].strip()))
            continue
        ch = re.search(r"^\s*CHANNEL\s+(\S+)\s*\+\s*(\S+)", body, re.M)
        if ch:
            out.append(Channel(ch.group(1), 0.0, "", "", None, None, False, None, f"{ch.group(1)} + {ch.group(2)}"))
    return out


def channels_from_table(path):
    """Channels of a cross-section table for ExtractXSecFromText (one reaction: "# reaction: 32Si(d,p)33Si",
    then "angle Ex=0.000 Ex=1.010 ..."); no xsec (known after the conversion)."""
    reaction, out = "", []
    for ln in Path(path).read_text(errors="replace").splitlines():
        s = ln.strip()
        m = re.match(r"#\s*reaction\s*:\s*(\S+)", s)
        if m:
            reaction = m.group(1)
        elif s and not s.startswith("#"):
            for tok in s.split()[1:]:
                m = re.fullmatch(r"Ex=([\d.]+)", tok)
                if m:
                    out.append(Channel(reaction, float(m.group(1)), transfer=_is_transfer(reaction), line=f"{reaction} {tok}"))
            break
    return out


def same_channels(a, b):
    """Two channel lists hold the same (reaction, Ex) set: e.g. a DWBA.root and the input it came from."""
    key = lambda cs: sorted((c.reaction, round(c.Ex, 3)) for c in cs if c.transfer)   # noqa: E731
    return key(a) == key(b)


# ---------------------------------------------------------------- matching
class Row:
    """One line of the match table.
    kind: "matched" | "iso" (a: config level, no channel) | "extra" (b: channel, no config level) |
          "near" (c: Ex mismatch, channel paired with the nearest unmatched level) |
          "dup" (d: several channels for one level) | "nochannel" (D21: reaction without any channel
          while others have one) | "new" (f: reaction only in DWBA) | "disabled" (channel of a disabled
          reaction) | "unused" (elastic / inelastic, or another beam / target) | "beam" (a config level of a
          reaction with another beam, that beam's channel without any DWBA channel while the same reaction
          with another beam has: isotropic, x that channel's mean DWBA xsec; informational, as SimTransfer).
    reaction: the config channel name (with several beams, e.g. "32S(d,p)33S"); ri: index in config.jsonc
    "reactions" (where edits go); ci: index in cfg.channels (reaction x beam).
    elab_bad: the channel's ELab differs from the config beam energy (e)."""
    def __init__(self, kind, reaction, ri=None, k=None, Ex=None, chans=(), elab_bad=False, note="", ci=None):
        self.kind, self.reaction, self.ri, self.k, self.Ex = kind, reaction, ri, k, Ex
        self.chans, self.elab_bad, self.note = list(chans), elab_bad, note
        self.ci = ci

    @property
    def ch(self):
        return self.chans[0] if self.chans else None


FLAGS = ("iso", "extra", "near", "dup", "nochannel", "new")


class Match:
    def __init__(self, rows, usable, applies, mean):
        self.rows = rows            # [Row]
        self.usable = usable        # some transfer channel belongs to an enabled reaction: DWBA is valid
        self.applies = applies      # some config level matches a channel exactly: SimTransfer uses DWBA
        self.mean = mean            # {channel index: mean DWBA xsec of its matched levels (mb), None before the calculation}

    def flagged(self):
        return [r for r in self.rows if r.kind in FLAGS or r.elab_bad]

    def needs_decision(self):
        return self.usable and bool(self.flagged())

    def blocked(self):
        """Why a run cannot start as is ("" when it can): duplicates and reactions without channels."""
        why = []
        if any(r.kind == "dup" for r in self.rows):
            why.append("a level has several DWBA channels: pick one")
        if no_channel(self, {i: default_choice(r) for i, r in enumerate(self.rows)}):
            why.append("a reaction has no DWBA channel while others have: add its channels, disable it, or simulate without DWBA")
        return "; ".join(why)


def match(cfg, chans):
    """Match config.jsonc levels (every enabled reaction with every beam: cfg.channels) with DWBA channels,
    by channel name, as SimTransfer."""
    rows = []
    enabled = [R for R in cfg.channels if R.enabled]
    by_name = {R.name: R for R in enabled}
    disabled = {R.name for R in cfg.channels if not R.enabled}
    # "beam(target," of every beam: a DWBA reaction with one of them is a reaction of this experiment
    prefixes = tuple(f"{bs.label}({cfg.target_name}," for bs in cfg.beams)
    ours = lambda name: name.startswith(prefixes)      # noqa: E731
    usable = False
    for c in chans:
        if not c.transfer:
            rows.append(Row("unused", c.reaction, chans=[c], Ex=c.Ex, note="elastic / inelastic"))
        elif c.reaction in by_name:
            usable = True
        elif c.reaction in disabled:
            rows.append(Row("disabled", c.reaction, chans=[c], Ex=c.Ex, note="stays disabled"))
        elif ours(c.reaction):
            pass                                        # grouped below as "new"
        else:
            rows.append(Row("unused", c.reaction, chans=[c], Ex=c.Ex, note="another beam / target"))
    elab_bad = lambda c: c.elab_u is not None and abs(c.elab_u - cfg.beam_E_MeVu) > ELAB_TOL   # noqa: E731

    mean, matched_any, has_match, per, sibling = {}, False, {}, {}, {}
    for R in enabled:
        ri, ci = R.ri, R.index
        cs = [c for c in chans if c.transfer and c.reaction == R.name]
        used = set()
        unmatched_lv = []
        xs = []
        rr = []
        for k, lv in enumerate(R.levels):
            hits = [c for c in cs if abs(c.Ex - lv[0]) <= TOL]
            if len(hits) > 1:
                used.update(id(c) for c in hits)
                rr.append(Row("dup", R.name, ri, k, lv[0], hits, any(elab_bad(c) for c in hits), ci=ci))
            elif hits:
                used.add(id(hits[0]))
                rr.append(Row("matched", R.name, ri, k, lv[0], hits, elab_bad(hits[0]), ci=ci))
                if hits[0].xsec is not None:
                    xs.append(hits[0].xsec)
            else:
                unmatched_lv.append(k)
        free = [c for c in cs if id(c) not in used]
        # pair each free channel with the nearest free level, closest pairs first
        pairs = sorted(((abs(c.Ex - R.levels[k][0]), n, k) for n, c in enumerate(free) for k in unmatched_lv))
        taken_c, taken_k = set(), set()
        for _, n, k in pairs:
            if n in taken_c or k in taken_k:
                continue
            taken_c.add(n)
            taken_k.add(k)
            c = free[n]
            rr.append(Row("near", R.name, ri, k, R.levels[k][0], [c], elab_bad(c),
                          f"ΔEx = {1000 * (c.Ex - R.levels[k][0]):+.0f} keV", ci=ci))
        for k in unmatched_lv:
            if k not in taken_k and cs:                 # no channel at all: one "nochannel" row below
                rr.append(Row("iso", R.name, ri, k, R.levels[k][0], note="isotropic", ci=ci))
        for n, c in enumerate(free):
            if n not in taken_c:
                rr.append(Row("extra", R.name, ri, None, c.Ex, [c], elab_bad(c), "not simulated", ci=ci))
        rr.sort(key=lambda r: (r.Ex if r.Ex is not None else 0))
        n_match = sum(1 for r in rr if r.kind == "matched")
        has_match[ci] = (n_match > 0, bool(cs))
        matched_any |= n_match > 0
        mean[ci] = (sum(xs) / len(xs)) if xs and len(xs) == n_match else None
        per[ci] = rr
    # as SimTransfer: DWBA is used when some level matches a channel within TOL (near misses do not count);
    # then every channel with levels needs a matched level, or the same reaction with another beam needs one
    # (then its levels are isotropic, x that channel's mean DWBA xsec), or the run aborts
    for R in enabled:
        ci = R.index
        rows += per[ci]
        if not matched_any:
            continue
        matched, any_ch = has_match[ci]
        if matched or not R.levels:
            continue
        sib = next((S for S in enabled if S.ri == R.ri and S is not R and has_match[S.index][0]), None)
        if sib is not None:
            rows[:] = [r for r in rows if not (r.ci == ci and r.kind == "iso")]
            for k, lv in enumerate(R.levels):
                rows.append(Row("beam", R.name, R.ri, k, lv[0], ci=ci,
                                note=f"no DWBA channel for this beam: isotropic, × the mean DWBA xsec of {sib.name}"))
            sibling[ci] = sib.index
            continue
        row = Row("nochannel", R.name, R.ri,
                  note="no level matches a DWBA channel" if any_ch else "no DWBA channel", ci=ci)
        row.has_channels = any_ch               # only Ex mismatches: fixing one of them is enough
        rows.append(row)
    # reactions only in DWBA (with a beam and the target of this experiment)
    new = {}
    for c in chans:
        if c.transfer and c.reaction not in by_name and c.reaction not in disabled and ours(c.reaction):
            new.setdefault(c.reaction, []).append(c)
    for name, cs in new.items():
        for c in sorted(cs, key=lambda c: c.Ex):
            rows.append(Row("new", name, chans=[c], Ex=c.Ex, elab_bad=elab_bad(c), note="reaction not in config.jsonc"))
    out = Match(rows, usable, matched_any, mean)
    out.sibling = sibling         # {channel index: the channel (same reaction, another beam) whose mean DWBA xsec it uses}
    out.chans = list(chans)
    return out


_KIND_TEXT = {"matched": "DWBA", "iso": "no channel: isotropic", "extra": "only in DWBA", "near": "Ex mismatch",
              "dup": "several channels", "nochannel": "reaction without any DWBA channel", "new": "reaction only in DWBA",
              "disabled": "reaction disabled", "unused": "not used", "beam": "no channel for this beam: isotropic"}


def kind_text(kind):
    return _KIND_TEXT.get(kind, kind)


def format_match(m):
    """The match as a text table (for `Solaris sim`)."""
    lines = [f"  {'reaction':<18s} {'config Ex':>9s}   {'DWBA channel':<28s} status"]
    for r in m.rows:
        ex = f"{r.Ex:9.3f}" if (r.Ex is not None and r.k is not None) else " " * 9
        ch = ", ".join(c.label() for c in r.chans)
        st = kind_text(r.kind) + (f" ({r.note})" if r.note and r.kind in ("near", "extra", "disabled", "unused") else "")
        if r.elab_bad:
            st += f"; ELab {r.ch.elab_u:g} MeV/u ≠ beam" if r.ch and r.ch.elab_u is not None else "; ELab ≠ beam"
        lines.append(f"  {r.reaction:<18s} {ex}   {ch:<28s} {st}")
    return "\n".join(lines)


def yield_rule(m, cfg):
    """The yield rule of rule b, as sentences with numbers where known (for the dialog / the log)."""
    out = []
    for R in cfg.channels:
        if not R.enabled:
            continue
        iso = [r for r in m.rows if r.ci == R.index and r.kind in ("iso", "near")]
        nm = sum(1 for r in m.rows if r.ci == R.index and r.kind == "matched")
        if iso and nm:
            mean = m.mean.get(R.index)
            num = f"{mean:.4g} mb" if mean is not None else "known after the DWBA calculation"
            out.append(f"{R.name}: a level without a DWBA channel is isotropic, with yield = its config xsec × "
                       f"the mean DWBA cross-section of the {nm} matched level(s) ({num}) × SF.")
        sib = getattr(m, "sibling", {}).get(R.index)
        if sib is not None:
            S = cfg.channels[sib]
            mean = m.mean.get(S.index)
            num = f"{mean:.4g} mb" if mean is not None else "known after the DWBA calculation"
            out.append(f"{R.name}: no DWBA channel for this beam: its levels are isotropic, with yield = their config "
                       f"xsec × the mean DWBA cross-section of {S.name} ({num}) × SF × the beam fraction.")
    return out


# ---------------------------------------------------------------- applying the user's decisions
# choices: {row index in m.rows: {"ex": "different" | "config" | "dwba",   (near rows)
#                                 "keep": channel index in row.chans,       (dup rows; None = undecided)
#                                 "elab": "anyway" | "fix"}}                 (rows with elab_bad)
def default_choice(row):
    c = {}
    if row.kind == "near":
        c["ex"] = "different"
    if row.kind == "dup":
        c["keep"] = None
    if row.elab_bad:
        c["elab"] = "anyway"
    return c


def no_channel(m, choices):
    """"nochannel" rows still unresolved: a reaction whose Ex mismatches are all left as "different state"."""
    fixed = {r.ci for i, r in enumerate(m.rows)
             if r.kind == "near" and (choices.get(i) or {}).get("ex") in ("config", "dwba")}
    return [r for r in m.rows if r.kind == "nochannel" and r.ci not in fixed]


def undecided(m, choices):
    """Rows that still need a decision before anything can run (duplicates without a pick)."""
    return [i for i, r in enumerate(m.rows) if r.kind == "dup" and (choices.get(i) or {}).get("keep") is None]


def dwba_edits_needed(m, choices):
    """True when the decisions change the DWBA input (then the DWBA must be calculated again)."""
    for i, r in enumerate(m.rows):
        c = choices.get(i) or {}
        if c.get("ex") == "config" or c.get("elab") == "fix" or (r.kind == "dup" and c.get("keep") is not None):
            return True
    return False


def apply_dwba(text, m, cfg, choices, today=None):
    """The DWBA input text with the decisions applied: a channel's Ex set to the config level's ("config"),
    its ELab set to the config beam energy ("fix"), and for a duplicate the channels not kept commented
    out (a "#" in front, so nothing is lost). Rows read from a DWBA.root (no row number) are skipped."""
    import datetime                                    # noqa: PLC0415
    today = today or datetime.date.today().isoformat()
    chs = channels_of(text)
    drop, changed = set(), set()
    for i, r in enumerate(m.rows):
        c = choices.get(i) or {}
        for n, ch in enumerate(r.chans):
            if ch.row is None or ch.row >= len(chs):
                continue
            d = chs[ch.row]
            if c.get("ex") == "config" and r.kind == "near":
                d["Ex [MeV]"] = f"{r.Ex:.3f}"
                changed.add(ch.row)
            if c.get("elab") == "fix":
                d["ELab"] = f"{cfg.beam_E_MeVu:g}MeV/u"
                changed.add(ch.row)
            if r.kind == "dup" and c.get("keep") is not None and n != c["keep"]:
                drop.add(ch.row)
    lines = text.split("\n")
    idx = [k for k, l in enumerate(lines) if is_channel_line(l)]
    for row, k in enumerate(idx):                     # only the lines that change are rewritten
        if row in changed:
            lines[k] = format_channel(chs[row])
        if row in drop:
            lines[k] = f"#{lines[k]}   # not used: another channel to the same state was kept (SolSim, {today})"
    return "\n".join(lines)


def apply_config(text, source, m, cfg, choices, add_dwba_states, mt=None, note="DWBA"):
    """The config.jsonc text with the decisions applied (comments kept):
    - "dwba": the config level's Ex becomes the channel's Ex;
    - add_dwba_states ("Update config.jsonc"): channels without a config level (only in DWBA, or an Ex
      mismatch treated as different states) become levels [Ex, 1.0, 1.0, 0] // Jpi (DWBA, date), and
      reactions only in DWBA are appended (enabled, side both, weight 1). Width 0: bound states have
      none; give an unbound state its width in the Kinematics tab. Nothing is removed.
    Returns (new_text, report {"ex": n, "levels": n, "reactions": [names]})."""
    import configcheck                                 # noqa: PLC0415
    import configedit                                  # noqa: PLC0415
    rep = {"ex": 0, "levels": 0, "reactions": []}
    for i, r in enumerate(m.rows):
        c = choices.get(i) or {}
        if r.kind == "near" and c.get("ex") == "dwba":
            text = configedit.set_value(text, source, ["reactions", r.ri, "levels", r.k, 0], configedit.literal(round(r.ch.Ex, 4)))
            rep["ex"] += 1
    if add_dwba_states:
        cfg2 = configcheck.load_text(text, source, allow_empty_levels=True)
        add = {}
        for i, r in enumerate(m.rows):
            c = choices.get(i) or {}
            if r.kind == "extra" or (r.kind == "near" and c.get("ex", "different") == "different"):
                add.setdefault(r.ri, []).append(r.ch)
        for ri, chs in add.items():
            R = cfg2.reactions[ri]
            wanted = [(lv[0], "") for lv in R.levels] + [(ch.Ex, ch.jp or "?", 0.0) for ch in chs]
            text, w = configedit.write_levels(text, source, ri, wanted, note=note)
            rep["levels"] += len(w["added"])
        new = {}
        for r in m.rows:
            if r.kind == "new":
                new.setdefault(r.reaction, []).append(r.ch)
        for name, chs in new.items():
            light = _RX.fullmatch(name).group(3)
            chs = sorted(chs, key=lambda c: c.Ex)
            R = {"light": light, "enabled": True, "side": "both", "weight": 1.0,
                 "levels": [[round(c.Ex, 4), 1.0, 1.0, 0.0] for c in chs]}
            text = configedit.append_reaction(text, source, R, [f"{c.jp or '?'} ({note})" for c in chs], note="SolSim (DWBA)")
            rep["reactions"].append(name)
    configcheck.load_text(text, source)
    return text, rep


# ---------------------------------------------------------------- channels from IAEA levels
# Shell-model filling order (as in a Woods-Saxon + spin-orbit well), (n, l, 2j); used to guess the orbital
# of a single-nucleon transfer: adding a nucleon -> the first orbital with that l, j not yet full,
# removing one -> the last orbital with that l, j that holds nucleons.
_SHELLS = [(0, 0, 1), (0, 1, 3), (0, 1, 1), (0, 2, 5), (1, 0, 1), (0, 2, 3), (0, 3, 7), (1, 1, 3), (0, 3, 5),
           (1, 1, 1), (0, 4, 9), (0, 4, 7), (1, 2, 5), (1, 2, 3), (2, 0, 1), (0, 5, 11), (0, 5, 9), (1, 3, 7),
           (1, 3, 5), (2, 1, 3), (2, 1, 1), (0, 6, 13), (1, 4, 9), (2, 2, 5), (0, 6, 11), (1, 4, 7), (3, 0, 1),
           (2, 2, 3), (0, 7, 15)]
_L_NAME = "spdfghijk"


def iaea_jp(jp):
    """IAEA Jpi -> (spin-pi for the DWBA line or "", note). One assignment, firm or tentative, is used
    ("(3/2)+" and "5/2(+)" -> "3/2+", "5/2+"); several candidates ("1/2- 3/2-") or none give ""."""
    s = jp.replace("(", "").replace(")", "").strip()
    tok = s.split()
    if len(tok) == 1 and re.fullmatch(r"\d+(/2)?[+-]", tok[0]):
        return tok[0], ("tentative" if "(" in jp else "")
    return "", (f"Jπ {jp}: pick one" if jp else "no Jπ")


def guess_orbital(reaction, gs_jp, jp, mt, n_two=1):
    """A guess of the transferred orbital for `reaction` from the target gs Jpi (e.g. "0+") to the
    state's Jpi (e.g. "3/2+"): the lowest l allowed by angular momentum and parity, then j and the
    node from the shell filling. Two nucleons: "<n_two>L=<lowest L>". "" when it cannot be guessed."""
    m = _RX.fullmatch(reaction)
    if not m or not re.fullmatch(r"\d+(/2)?[+-]", gs_jp or "") or not re.fullmatch(r"\d+(/2)?[+-]", jp or ""):
        return ""
    az = [mt.lookup(x) for x in m.groups()]
    if any(a is None for a in az):
        return ""
    (A, Z), (a, za), (b, zb), _ = az
    ji2, jf2 = _twice(gs_jp[:-1]), _twice(jp[:-1])
    flip = gs_jp[-1] != jp[-1]                       # parity change -> odd l
    dn, dz = (a - za) - (b - zb), za - zb            # nucleons the target gains
    if abs(dn) + abs(dz) == 2:
        for L in range(abs(ji2 - jf2) // 2, (ji2 + jf2) // 2 + 1):
            if L % 2 == flip:
                return f"{n_two}L={L}"
        return ""
    if abs(dn) + abs(dz) != 1:
        return ""
    adding = (dn + dz) > 0
    count = (A - Z) if dn else Z                     # neutrons or protons of the target
    for l in range(0, 9):
        if l % 2 != flip:
            continue
        for j2 in (2 * l - 1, 2 * l + 1):
            if j2 < 1 or not (abs(ji2 - j2) <= jf2 <= ji2 + j2):
                continue
            filled, picks = 0, []
            for n, ll, jj in _SHELLS:
                if (ll, jj) == (l, j2):
                    picks.append((n, _major(filled)))
                filled += jj + 1
            if not picks:
                continue
            here = _major(count) if adding else _major(count - 1)      # shell of the next / last nucleon
            side = [p for p in picks if (p[1] >= here if adding else p[1] <= here)] or picks   # empty / filled side
            n = min(side, key=lambda p: abs(p[1] - here))[0]
            return f"{n}{_L_NAME[l]}{j2}/2"
    return ""


_MAGIC = (2, 8, 20, 28, 50, 82, 126, 184)


def _major(k):
    """Index of the major shell (between magic numbers) holding the nucleon slot k (0-based)."""
    return next((i for i, mg in enumerate(_MAGIC) if k < mg), len(_MAGIC))


def channels_from_levels(reaction, levels, template, mt, gs_jp=""):
    """New channel dicts for IAEA levels (nucdata.Level) of the heavy recoil of `reaction`. ELab,
    potentials and "additional" come from `template` (a channel dict); gs-spin from the template, else
    from `gs_jp` (the target's IAEA gs). spin-pi from IAEA when it is one assignment; the orbital is
    guessed (guess_orbital) for transfer, "none" otherwise. The comment says what to check."""
    two = re.fullmatch(r"(\d+)L=\d+", template.get("orbital", ""))
    gs_jp_clean, _ = iaea_jp(gs_jp) if gs_jp else ("", "")
    gs_spin = template.get("gs-spin") or (gs_jp_clean[:-1] if gs_jp_clean else "")
    if gs_jp_clean and gs_spin != gs_jp_clean[:-1]:
        gs_jp_clean = ""                             # the template's gs-spin differs: no parity known
    rx = _RX.fullmatch(reaction)
    az = mt.lookup(rx.group(1)) if rx else None
    if not gs_jp_clean and gs_spin == "0" and az and az[1] % 2 == 0 and (az[0] - az[1]) % 2 == 0:
        gs_jp_clean = "0+"                           # even-even target: the gs is 0+
    out = []
    for L in levels:
        jp, note = iaea_jp(L.jp)
        notes = ["IAEA"] + ([note] if note else [])
        if _is_transfer(reaction):
            orb = guess_orbital(reaction, gs_jp_clean, jp, mt, int(two.group(1)) if two else 1)
            notes.append("orbital guessed" if orb else "orbital?")
        else:
            orb = "none"
        out.append({"reaction": reaction, "gs-spin": gs_spin, "orbital": orb, "spin-π (Ex)": jp,
                    "Ex [MeV]": f"{L.Ex:.3f}", "ELab": template.get("ELab", ""),
                    "in potential": template.get("in potential", ""), "out potential": template.get("out potential", ""),
                    "additional": template.get("additional", "") if not _is_transfer(reaction) else "",
                    "comment": ", ".join(notes)})
    return out


def missing_channels(m, cfg, mt):
    """New channel dicts (CH_COLS) for the config levels without a channel ("Add missing channels in DWBA
    tab"): reaction, Ex, ELab from the beam energy, potentials guessed from the particles; gs-spin,
    orbital and spin-pi are left empty for the user."""
    out = []
    want = []
    for r in m.rows:
        R = cfg.channels[r.ci] if r.ci is not None else None
        if R is not None and R.beam_label != R.beam_name:
            continue                    # an isomeric beam ("32Si[1.5]"): not a Ptolemy reaction
        if r.kind in ("iso", "beam"):
            want.append((r.reaction, r.Ex))
        elif r.kind == "nochannel" and not getattr(r, "has_channels", False):   # else its levels are "iso" rows
            want += [(R.name, lv[0]) for lv in R.levels]
    for name, ex in want:
        rx = _RX.fullmatch(name)
        a, b = (rx.group(2), rx.group(3)) if rx else ("", "")
        out.append({"reaction": name, "gs-spin": "", "orbital": "", "spin-π (Ex)": "", "Ex [MeV]": f"{ex:.3f}",
                    "ELab": f"{cfg.beam_E_MeVu:g}MeV/u", "in potential": _POT_GUESS.get(a, ""),
                    "out potential": _POT_GUESS.get(b, ""), "additional": "", "comment": ""})
    return out
