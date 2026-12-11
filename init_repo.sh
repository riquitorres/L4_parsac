#!/bin/bash
# One-off after copying this folder somewhere new (no .git yet): make it a git repository with GOTM as a submodule at
# the commit Lake Erie phase IV uses, then build.   bash init_repo.sh
set -e
cd "$(dirname "$0")"
[ -d .git ] || git init -q
[ -d code/gotm/.git ] || [ -f code/gotm/.git ] || { rm -rf code/gotm; git submodule add -q https://github.com/gotm-model/code.git code/gotm; }
git -C code/gotm checkout -q e13cbac5 && git submodule update --init --recursive
chmod +x build.sh init_repo.sh parsac/*.sh tools/*.sh
echo "now: bash build.sh"
