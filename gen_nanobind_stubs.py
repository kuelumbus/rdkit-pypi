"""Generate .pyi stubs for RDKit's nanobind extension modules.

Usage: python gen_nanobind_stubs.py <path to the installed rdkit package>

A .pyi is written next to every compiled module (rdkit/Chem/rdchem.pyi next to
rdchem.abi3.so) and a py.typed marker is added, so type checkers read the
stubs for the extensions and the real sources for the pure-Python modules.
"""

import ast
import importlib
import os
import re
import sys
from pathlib import Path

from nanobind.stubgen import main as nb_stubgen


def extension_modules(pkg_dir):
    mods = []
    for path in sorted(pkg_dir.rglob("*")):
        if path.suffix not in (".so", ".pyd"):
            continue
        rel = path.relative_to(pkg_dir)
        if rel.parts[0] in ("rdkit.libs", ".dylibs"):
            continue
        mods.append((
            "rdkit." + ".".join(rel.parts[:-1] + (rel.name.split(".")[0],)),
            path.with_name(rel.name.split(".")[0] + ".pyi"),
        ))
    return mods


def split_params(params):
    """Split a parameter list at top-level commas."""
    parts, depth, start, quote = [], 0, 0, None
    for i, ch in enumerate(params):
        if quote:
            if ch == quote and params[i - 1] != "\\":
                quote = None
        elif ch in "'\"":
            quote = ch
        elif ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        elif ch == "," and depth == 0:
            parts.append(params[start:i])
            start = i + 1
    parts.append(params[start:])
    return [p.strip() for p in parts if p.strip()]


DEF_RE = re.compile(r"^(\s*def \w+\()(.*)(\)\s*->.*:.*)$")


def fix_signature(line):
    """Make required parameters that follow defaulted ones keyword-only.

    nanobind allows `f(a=1, b)` but Python syntax does not.
    """
    m = DEF_RE.match(line)
    if not m:
        return line
    params = split_params(m.group(2))
    if any(p in ("*", "/") or p.startswith("*") for p in params):
        return line
    seen_default = False
    for i, p in enumerate(params):
        has_default = "=" in p.split(":", 1)[-1] if ":" in p else "=" in p
        if has_default:
            seen_default = True
        elif seen_default:
            params.insert(i, "*")
            return m.group(1) + ", ".join(params) + m.group(3)
    return line


# Enum members that are Python keywords (RGroupCoreAlignment.None)
KEYWORD_MEMBER_RE = re.compile(r"^(\s+)(None|True|False) = (.*)$")


def postprocess(text):
    out = []
    for line in text.splitlines():
        line = fix_signature(line)
        line = KEYWORD_MEMBER_RE.sub(
            r"\1# \2 = \3  (not a valid Python identifier, use getattr)", line
        )
        out.append(line)
    return "\n".join(out) + "\n"


def main():
    pkg_dir = Path(sys.argv[1]).resolve()
    mods = extension_modules(pkg_dir)

    # Python >= 3.8 on Windows ignores PATH when resolving the DLLs an
    # extension depends on (cairo, freetype, ... from vcpkg for rdMolDraw2D).
    # setup.py puts those directories on PATH, so register them explicitly.
    dll_dirs = []
    if sys.platform == "win32":
        for entry in os.environ.get("PATH", "").split(os.pathsep):
            if entry and os.path.isdir(entry):
                dll_dirs.append(os.add_dll_directory(entry))

    # Import everything first so that types registered by other modules
    # (e.g. rdchem.Mol used in rdForceField) resolve to Python names
    # instead of C++ names such as "RDKit::ROMol".
    for name, _ in mods:
        try:
            importlib.import_module(name)
        except Exception as exc:  # report, the stubgen call below will fail too
            print(f"warning: cannot import {name}: {exc}", file=sys.stderr)

    failed = []
    for name, pyi in mods:
        try:
            nb_stubgen(["-q", "-m", name, "-o", str(pyi)])
            text = postprocess(pyi.read_text(encoding="utf-8"))
            ast.parse(text, filename=str(pyi))
            pyi.write_text(text, encoding="utf-8")
        except Exception as exc:
            failed.append(name)
            print(f"warning: dropping stub for {name}: {exc}", file=sys.stderr)
            pyi.unlink(missing_ok=True)

    (pkg_dir / "py.typed").write_text("")
    print(f"nanobind stubs: {len(mods) - len(failed)}/{len(mods)} modules", file=sys.stderr)


if __name__ == "__main__":
    main()
