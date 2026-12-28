"""Read or restore exact archived figure exports without rerunning any analysis."""
import hashlib
import json
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = json.loads((HERE / "artifact_archive.json").read_text())
FILES = {r["path"]: r for r in ARCHIVE["files"]}


def blob_sha(data):
    return hashlib.sha1(f"blob {len(data)}\0".encode("ascii") + data).hexdigest()


def read_artifact(path):
    """Return bytes only if they match the original Git blob identity."""
    path = Path(path).as_posix()
    expected = FILES[path]["git_blob_sha1"]
    local = HERE / path
    if local.is_file():
        data = local.read_bytes()
        if blob_sha(data) == expected:
            return data
    spec = f'{ARCHIVE["source_commit"]}:visualizations/{path}'
    result = subprocess.run(
        ["git", "show", spec], cwd=HERE, capture_output=True
    )
    if result.returncode:
        raise RuntimeError(
            f"Archived file {path} is unavailable. From a Git clone run: "
            f'git fetch origin refs/heads/{ARCHIVE["archive_branch"]}'
        )
    if blob_sha(result.stdout) != expected:
        raise RuntimeError(f"Archived Git blob mismatch: {path}")
    return result.stdout


def restore_all():
    # Preflight all targets so a modified export is never silently overwritten.
    pending = {}
    for path, record in FILES.items():
        local = HERE / path
        if local.exists():
            if not local.is_file() or blob_sha(local.read_bytes()) != record["git_blob_sha1"]:
                raise RuntimeError(f"Refusing to overwrite modified export: {path}")
        else:
            pending[path] = read_artifact(path)
    for path, data in pending.items():
        local = HERE / path
        local.parent.mkdir(parents=True, exist_ok=True)
        local.write_bytes(data)
    print(f"Restored {len(pending)} exact archived exports; {len(FILES)} total verified.")


if __name__ == "__main__":
    restore_all()
