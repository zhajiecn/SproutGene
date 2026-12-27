"""Build an isolated Windows candidate from this checkout. Never overwrite a run."""
from pathlib import Path
import platform
import sys
import subprocess


ROOT = Path(__file__).resolve().parents[1]


def build(output):
    from PIL import Image
    from PyInstaller.__main__ import run

    if sys.platform != "win32" or platform.machine().lower() not in {"amd64", "x86_64"}:
        raise RuntimeError("Use Windows x64")
    if sys.maxsize <= 2**32:
        raise RuntimeError("Use a 64-bit interpreter")
    output = Path(output).absolute()
    if output.resolve() != output or not output.is_relative_to(ROOT / ".local/windows/runs"):
        raise ValueError("Expected a new local Windows run")
    output.mkdir(parents=True)
    work = output / "build"
    work.mkdir()
    with Image.open(ROOT / "assets/macos/SproutGene.png") as icon:
        icon.save(work / "SproutGene.ico", sizes=[(n, n) for n in (16, 24, 32, 48, 64, 128, 256)])
    run([str(ROOT / "SproutGene.windows.spec"), "--distpath", str(output / "dist"),
         "--workpath", str(work), "--log-level", "WARN"])
    if not (output / "dist/SproutGene/SproutGene.exe").is_file():
        raise RuntimeError("Missing Windows executable")
    # A dedicated onedir executable is copied out of the installation before exit.
    supervisor = output / "dist/SproutGene/_internal/WindowsUpdater"
    subprocess.run([sys.executable, "-m", "PyInstaller", "--onedir", "--console",
                    "--noupx", "--log-level", "WARN", "--name", "Update",
                    "--specpath", str(work), "--workpath", str(work / "helper"),
                    "--distpath", str(output / "supervisor"),
                    "--paths", str(ROOT / "sproutgene/platform"),
                    str(ROOT / "scripts/windows_update_helper.py")], check=True)
    (output / "supervisor/Update").rename(supervisor)


if __name__ == "__main__":
    build(sys.argv[1])
