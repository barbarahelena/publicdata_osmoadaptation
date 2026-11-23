#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
pixi install
pixi run install-curatedmd
