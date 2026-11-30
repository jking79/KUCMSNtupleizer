#!/usr/bin/env python3
"""Download MET ROOT files from the LPC skims_vAdjAmp EOS directory."""

from pathlib import Path, PurePosixPath
import re
import subprocess
import sys

ENDPOINT = "root://cmseos.fnal.gov"
REMOTE_DIR = "/store/user/lpcsusylep/malazaro/KUCMSSkims/skims_vAdjAmp"
LOCAL_DIR = Path.cwd() / "MET_adjamp"
PATTERN = re.compile(r"^MET_.*\.root$")


def main() -> int:
    try:
        listing = subprocess.run(
            ["xrdfs", ENDPOINT, "ls", REMOTE_DIR],
            check=True,
            text=True,
            capture_output=True,
        ).stdout
    except FileNotFoundError:
        print("ERROR: xrdfs was not found; run this from an LPC environment with XRootD loaded.", file=sys.stderr)
        return 1
    except subprocess.CalledProcessError as exc:
        print(exc.stderr or f"ERROR: xrdfs failed with exit code {exc.returncode}", file=sys.stderr)
        return exc.returncode or 1

    files = sorted(
        name
        for line in listing.splitlines()
        if (name := PurePosixPath(line.strip()).name) and PATTERN.match(name)
    )
    if not files:
        print(f"No MET ROOT files found in {REMOTE_DIR}", file=sys.stderr)
        return 1

    LOCAL_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Found {len(files)} MET ROOT files; saving to {LOCAL_DIR}")

    for name in files:
        source = f"{ENDPOINT}/{REMOTE_DIR}/{name}"
        destination = str(LOCAL_DIR) + "/"
        print(f"Downloading {name}", flush=True)
        try:
            subprocess.run(
                ["xrdcp", source, destination],
                check=True,
            )
        except FileNotFoundError:
            print("ERROR: xrdcp was not found; run this from an LPC environment with XRootD loaded.", file=sys.stderr)
            return 1
        except subprocess.CalledProcessError as exc:
            print(f"ERROR: xrdcp failed for {name} (exit code {exc.returncode})", file=sys.stderr)
            return exc.returncode or 1

    print("All MET adjamp files downloaded.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

