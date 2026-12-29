"""Create reproducible project ZIPs only from the reviewed website manifest."""
import hashlib
import io
import json
from pathlib import Path
import re
import sys
import zipfile

root = Path(__file__).resolve().parents[1] / "benchmarks"
out = root / "downloads"
check = "--check" in sys.argv
if not check:
    out.mkdir(exist_ok=True)
expected = set()
for project in json.load(sys.stdin):
    case = project["id"]
    if not re.fullmatch(r"[\w-]+", case):
        raise ValueError(case)
    folder = f"AgentFEM-{case}"
    dest = out / (folder + ".zip")
    expected.add(dest)
    files = {"README.md": project["readme"].encode()}
    for name, digest in project["files"].items():
        src = root / "assets" / case / name
        if not re.fullmatch(r"[\w-]+\.[\w]+", name) or src.is_symlink() or name in files:
            raise ValueError(name)
        data = src.read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"File not approved: {src}")
        files[name] = data
    if not {"agentfem.toml", "case.py"} <= files.keys():
        raise ValueError(f"Incomplete project: {case}")
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as archive:
        for name, data in files.items():
            entry = zipfile.ZipInfo(f"{folder}/{name}")
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            archive.writestr(entry, data, compress_type=zipfile.ZIP_DEFLATED)
    if not check:
        dest.write_bytes(buf.getvalue())
    with zipfile.ZipFile(dest) as archive:
        if len(archive.namelist()) != len(files) or archive.testzip() is not None:
            raise ValueError(f"Invalid ZIP: {case}")
        for name, data in files.items():
            if archive.read(f"{folder}/{name}") != data:
                raise ValueError(f"Stale file: {case}/{name}")
if set(out.glob("*.zip")) != expected:
    raise ValueError("Unexpected archive in downloads")
print(f"Checked {len(expected)} ZIPs")
