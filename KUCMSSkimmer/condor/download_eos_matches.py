#!/usr/bin/env python3

import argparse
import subprocess
import sys
from pathlib import Path, PurePosixPath
import fnmatch

def main():
    parser = argparse.ArgumentParser(
        description="Download EOS files whose names contain a given string."
    )
    parser.add_argument("eos_path", help="EOS directory, e.g. /store/user/name/data")
    parser.add_argument("match", help="Case-sensitive substring to find in filenames")
    parser.add_argument("local_dir", help="Local destination directory")
    parser.add_argument(
        "--endpoint",
        default="root://cmseos.fnal.gov",
        help="XRootD endpoint (default: root://cmseos.fnal.gov)",
    )
    args = parser.parse_args()

    destination = Path(args.local_dir)
    destination.mkdir(parents=True, exist_ok=True)

    listing = subprocess.run(
        ["xrdfs", args.endpoint, "ls", "-l", args.eos_path],
        text=True,
        capture_output=True,
    )
    if listing.returncode:
        print(listing.stderr.strip(), file=sys.stderr)
        return listing.returncode

    matches = []
    for line in listing.stdout.splitlines():
        fields = line.split()
        if len(fields) < 2:
            continue

        mode = fields[0]
        entry = fields[-1]
        name = PurePosixPath(entry).name

        # Long listings mark directories with a mode beginning in "d".
        #if mode.startswith("d") or not fnmatch.fnmatchcase(name, args.match):
        if mode.startswith("d") or args.match not in name:
            continue

        remote_path = entry if entry.startswith("/") else (
            args.eos_path.rstrip("/") + "/" + entry
        )
        matches.append((name, remote_path))

    if not matches:
        print(f"No files containing {args.match!r} found in {args.eos_path}")
        return 0

    failures = 0
    for name, remote_path in matches:
        source = f"{args.endpoint.rstrip('/')}//{remote_path.lstrip('/')}"
        print(f"Downloading {name}")
        result = subprocess.run(["xrdcp", source, str(destination / name)])
        if result.returncode:
            print(f"Failed: {name}", file=sys.stderr)
            failures += 1

    print(f"Matched {len(matches)} file(s); {failures} transfer(s) failed.")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
