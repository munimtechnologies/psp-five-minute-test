#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. Written by AI agents working for MV2 of Munim, Inc.
"""Fetch the frozen v0.1 code that patchclock2 0.2.0 imports, at pinned commits,
and verify every file (git blob sha1 or sha256). Any mismatch exits non-zero."""
import hashlib
import sys
import time
import urllib.request

BASE = "https://raw.githubusercontent.com/munimtechnologies/psp-five-minute-test/"
PINS = (
    ("1ede6866ca98fc1d750ec4ded50d4aa055210b80", "patchclock/patchclock.py", "patchclock.py",
     "blob", "baa3cc16783c7e62ce7efe9c8ff7812ccc39bffe"),
    ("a025a506d2092e982e82e87c2c27e4f2a477fa98", "psp5min/p5min.py", "p5min.py",
     "sha256", "310727b815768e4937f606d72814db4d4bcf9106aa9a9b2fe8f1fea6351d05a4"),
    ("f13f8d6dc800c9f5cf3212094a95d05a0e3dd2b0", "alfven/psp5alf.py", "psp5alf.py",
     "sha256", "6fc3e1fb0cd04bde5ec75eec7aee87ebae444469b5dfa84d76b2252e80dac18d"),
)


def digest(kind: str, data: bytes) -> str:
    if kind == "blob":
        return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()
    return hashlib.sha256(data).hexdigest()


def get(url: str) -> bytes:
    last = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except Exception as exc:  # noqa: BLE001
            last = exc
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(f"download failed: {url}: {last}")


def main() -> int:
    rc = 0
    for commit, path, local, kind, want in PINS:
        data = get(BASE + commit + "/" + path)
        got = digest(kind, data)
        ok = got == want
        print(f"PIN {local} commit={commit[:10]} {kind}={got} want={want} {'OK' if ok else 'MISMATCH'}")
        if not ok:
            rc = 1
            continue
        with open(local, "wb") as fh:
            fh.write(data)
    print(f"PIN_RESULT rc={rc}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
