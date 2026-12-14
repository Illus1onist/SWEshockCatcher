"""ASCII uniform/nonuniform OpenFOAM internal fields; no binary/compression support."""
from pathlib import Path
import re
_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"

def _strip_comments(txt: str) -> str:
    txt = re.sub(r"/\*.*?\*/", " ", txt, flags=re.S)
    txt = re.sub(r"//[^\n]*", " ", txt)
    return txt


def _internal_block(txt: str) -> str:
    """Return the text after 'internalField' up to the matching ';'."""
    txt = _strip_comments(txt)
    m = re.search(r"\binternalField\b", txt)
    if not m:
        raise ValueError("no internalField entry")
    i = m.end()
    depth = 0
    for j in range(i, len(txt)):
        ch = txt[j]
        if ch in "({":
            depth += 1
        elif ch in ")}":
            depth -= 1
        elif ch == ";" and depth <= 0:
            return txt[i:j]
    raise ValueError("unterminated internalField entry")


def read_scalar_field(path: Path, n_expected: int | None = None) -> list[float]:
    block = _internal_block(path.read_text(errors="replace"))
    m = re.match(r"\s*uniform\s+(" + _NUM + r")\s*$", block.strip())
    if m:
        n = n_expected if n_expected else 1
        return [float(m.group(1))] * n
    m = re.search(r"nonuniform\s+List<scalar>\s+(\d+)\s*\((.*)\)\s*$", block, re.S)
    if not m:
        raise ValueError(f"{path}: unsupported internalField format")
    count = int(m.group(1))
    values = [float(v) for v in re.findall(_NUM, m.group(2))]
    if len(values) != count:
        raise ValueError(f"{path}: declared {count} values, parsed {len(values)}")
    return values


def read_vector_field(path: Path, n_expected: int | None = None) -> list[tuple[float, float, float]]:
    block = _internal_block(path.read_text(errors="replace"))
    m = re.match(r"\s*uniform\s*\(\s*(" + _NUM + r")\s+(" + _NUM + r")\s+(" + _NUM + r")\s*\)\s*$",
                 block.strip())
    if m:
        v = (float(m.group(1)), float(m.group(2)), float(m.group(3)))
        n = n_expected if n_expected else 1
        return [v] * n
    m = re.search(r"nonuniform\s+List<vector>\s+(\d+)\s*\((.*)\)\s*$", block, re.S)
    if not m:
        raise ValueError(f"{path}: unsupported internalField format")
    count = int(m.group(1))
    vecs = [tuple(float(c) for c in g) for g in
            re.findall(r"\(\s*(" + _NUM + r")\s+(" + _NUM + r")\s+(" + _NUM + r")\s*\)", m.group(2))]
    if len(vecs) != count:
        raise ValueError(f"{path}: declared {count} vectors, parsed {len(vecs)}")
    return vecs


# --------------------------------------------------------------------------- #
# case geometry helpers
# --------------------------------------------------------------------------- #
