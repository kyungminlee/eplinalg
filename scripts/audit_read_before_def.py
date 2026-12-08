"""Textual read-before-definition scan for fixed-form Fortran.

For every name declared in a routine's ".. Local Scalars .." block, walk
the executable body in source order and classify the FIRST occurrence:

  def  -- LHS of an assignment, a DO index, an actual argument of a CALL
          (assumed possibly intent(out)), or named in DATA/READ/SAVE-init
  use  -- anything else

A first-occurrence "use" is a read of an undefined variable.  Not path
sensitive: it will not catch "defined on one branch only", and a name
whose first textual occurrence is a CALL arg is assumed defined there
even if that CALL is unreachable.  It is a lower bound, not a proof.
"""
import re, sys, pathlib, collections

DECL = re.compile(r'^\s{6,}(?:LOGICAL|INTEGER|REAL|DOUBLE\s+PRECISION|COMPLEX|CHARACTER)'
                  r'(?:\s*\*\s*\d+|\s*\(\s*KIND\s*=\s*\w+\s*\))?\s+(.*)$', re.I)
NAME = re.compile(r'\b[A-Z_]\w*\b')
QUOTED = re.compile(r"'[^']*'|\"[^\"]*\"")

OPTOK = re.compile(r'\.[A-Z]+\.')

def denude(s):
    """Blank out character literals and .OP. tokens so 'S' and .GT.
    aren't read as variable names."""
    s = QUOTED.sub(lambda m: ' ' * len(m.group(0)), s)
    return OPTOK.sub(lambda m: ' ' * len(m.group(0)), s)
SPEC = re.compile(r'\s*(IMPLICIT|PARAMETER|EXTERNAL|INTRINSIC|COMMON|SAVE|DATA|EQUIVALENCE|'
                  r'DIMENSION|LOGICAL|INTEGER|REAL|DOUBLE|COMPLEX|CHARACTER|USE|IMPORT)\b', re.I)

def units(path):
    """Split a file into (name, [physical lines]) program units."""
    src = path.read_text(errors='replace').splitlines()
    heads = [i for i, l in enumerate(src)
             if re.match(r'\s{6,}(RECURSIVE\s+)?(SUBROUTINE|.*\bFUNCTION)\s+\w+\s*\(', l, re.I)
             and l[:1] not in '*cC!']
    if not heads:
        return []
    heads.append(len(src))
    out = []
    for a, b in zip(heads, heads[1:]):
        m = re.search(r'(SUBROUTINE|FUNCTION)\s+(\w+)', src[a], re.I)
        out.append((m.group(2).upper() if m else '?', src[a:b]))
    return out

def logical(lines):
    """Yield (index, joined-statement) with fixed-form continuations merged."""
    out = []
    for raw in lines:
        if not raw.strip() or raw[:1] in '*cC!':
            continue
        if len(raw) > 5 and raw[5] not in ' 0' and out:
            out[-1] = (out[-1][0], out[-1][1] + ' ' + denude(raw[6:].upper()).strip())
        else:
            out.append((len(out), denude((raw[6:] if len(raw) > 6 else '').upper())))
    return out

def scan_unit(lines):
    locals_, in_local, stmtfn = set(), False, set()
    for raw in lines:
        if raw[:1] in '*cC!':
            u = raw.upper()
            if 'LOCAL SCALARS' in u:
                in_local = True
            elif '..' in raw:
                in_local = False
            continue
        if in_local:
            m = DECL.match(raw)
            if m:
                locals_ |= set(NAME.findall(m.group(1).upper()))
    if not locals_:
        return []

    stmts = logical(lines)
    # statement-function dummies are never assigned, by design
    for _, s in stmts:
        sf = re.match(r'\s*[A-Z_]\w*\s*\(([A-Z_ ,\w]*)\)\s*=(?!=)', s)
        if sf and all(a.strip().isidentifier() for a in sf.group(1).split(',') if a.strip()):
            stmtfn |= set(NAME.findall(sf.group(1)))
    # PARAMETERs and DATA-initialised SAVEs are declared inside the Local
    # Scalars block in places (dlarrf KTRYMAX, dgeqrt USE_RECURSIVE_QR,
    # dlamch FIRST) -- neither is an undefined variable.
    params = set()
    for _, s in stmts:
        if re.match(r'\s*(PARAMETER|DATA)\b', s):
            params |= set(NAME.findall(s))
    cand = locals_ - stmtfn - params

    seen, bad = set(), []
    for _, s in stmts:
        # specification statements and the unit header are neither a read
        # nor a write -- skip without marking anything as seen
        if SPEC.match(s) or re.match(r'\s*(RECURSIVE\s+)?(SUBROUTINE|\w[\w ]*FUNCTION)\s+\w+', s):
            continue
        defs = set()
        body = re.sub(r'^\s*IF\s*\((?:[^()]|\([^()]*\))*\)\s*', '', s)
        m = re.match(r'\s*([A-Z_]\w*)\s*(?:\((?:[^()]|\([^()]*\))*\))?\s*=(?!=)', body)
        if m:
            defs.add(m.group(1))
        m = re.match(r'\s*DO\s+\d*\s*([A-Z_]\w*)\s*=', s)
        if m:
            defs.add(m.group(1))
        if re.match(r'\s*(CALL|READ)\b', body):
            defs |= set(NAME.findall(body))
        occ = [n for n in NAME.findall(s) if n in cand and n not in seen]
        for n in occ:
            if n in defs:
                seen.add(n)
            else:
                bad.append((n, s.strip()[:70]))
                seen.add(n)
    return bad

roots = [pathlib.Path(p) for p in sys.argv[1:]]
files = sorted(f for r in roots for f in r.rglob('*.f'))
tot = 0
for f in files:
    for uname, ulines in units(f):
        for n, ctx in scan_unit(ulines):
            tot += 1
            print(f'{f.name:24s} {uname:20s} {n:18s} {ctx}')
print(f'--- {len(files)} files, {tot} first-occurrence reads', file=sys.stderr)
