#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
export LC_ALL=C
cd "$(dirname "$0")"
python3 -B verify.py
