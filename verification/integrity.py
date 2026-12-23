"""Check the bytes of the distributed files against the local SHA256SUMS."""

from hashlib import file_digest
from pathlib import Path, PurePosixPath
import re
import sys

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "SHA256SUMS"


def main():
    seen = set()
    failed = []
    for number, line in enumerate(MANIFEST.read_text(encoding="utf-8").splitlines(), 1):
        entry = re.fullmatch(r"([0-9a-f]{64})  ([a-zA-Z0-9_./-]+)", line)
        if not entry:
            raise ValueError(f"Invalid manifest entry at line {number}")
        digest, name = entry.groups()
        rel = PurePosixPath(name)
        path = ROOT / rel
        if (
            rel.is_absolute()
            or ".." in rel.parts
            or name != rel.as_posix()
            or name in seen
            or not path.resolve().is_relative_to(ROOT)
            or path.is_symlink()
        ):
            raise ValueError(f"Invalid or duplicate path at line {number}")
        seen.add(name)
        if not path.is_file():
            failed.append(f"Missing file: {name}")
            continue
        with path.open("rb") as stream:
            actual = file_digest(stream, "sha256").hexdigest()
        if actual != digest:
            failed.append(f"Checksum mismatch: {name}")
    if not seen:
        raise ValueError("Empty manifest")
    if failed:
        print("\n".join(failed), file=sys.stderr)
        return 1
    print(f"All {len(seen)} listed files match SHA256SUMS.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
