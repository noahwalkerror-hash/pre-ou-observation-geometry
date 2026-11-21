"""Start the explorer with a private Python environment in this checkout."""

import os
from pathlib import Path
import subprocess
import sys


def main() -> int:
    if sys.version_info < (3, 11):
        sys.exit("The explorer requires Python 3.11 or newer.")

    root = Path(__file__).resolve().parent
    env = root / ".venv"
    scripts = env / ("Scripts" if os.name == "nt" else "bin")
    python = scripts / ("python.exe" if os.name == "nt" else "python")
    pip = scripts / ("pip.exe" if os.name == "nt" else "pip")
    if not python.is_file() or not pip.is_file():
        print("Creating a Python environment in .venv ...", flush=True)
        subprocess.run([sys.executable, "-m", "venv", env], check=True)

    print("Checking dependencies (the first launch downloads them) ...", flush=True)
    subprocess.run(
        [python, "-m", "pip", "install", "--disable-pip-version-check",
         "--quiet", "-r", "requirements.txt"],
        cwd=root, check=True,
    )
    return subprocess.call(
        [python, "-m", "streamlit", "run", "app.py", "--server.address=127.0.0.1",
         *sys.argv[1:]],
        cwd=root,
    )


if __name__ == "__main__":
    try:
        sys.exit(main())
    except subprocess.CalledProcessError as error:
        sys.exit(error.returncode)
    except KeyboardInterrupt:
        sys.exit(130)
