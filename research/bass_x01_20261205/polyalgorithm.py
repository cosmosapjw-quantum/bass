"""Launch the X0.1 Rust executable. All solver and observable code is native."""
import os
from pathlib import Path
import subprocess
import sys


def run_native(command, *arguments):
    project = Path(__file__).resolve().parents[2]
    override = os.environ.get("BASS_X01_BIN")
    if override:
        executable = Path(override).expanduser().resolve()
    else:
        target = Path(os.environ.get("CARGO_TARGET_DIR", project / "_rustcore" / "target"))
        suffix = ".exe" if sys.platform == "win32" else ""
        executable = target.expanduser().resolve() / "release" / "examples" / ("x01_thomson" + suffix)
    if not executable.is_file():
        raise SystemExit(
            f"Rust solver missing at {executable}. Run cargo build --release --locked "
            "--manifest-path _rustcore/Cargo.toml --example x01_thomson from the checkout, "
            "or set BASS_X01_BIN to its full path."
        )
    subprocess.run([str(executable), command, *map(str, arguments)], check=True)
