#!/usr/bin/env bash
# Link local LDC input data into the project without copying or committing it.
#
# Usage: CATPYLISA_DATA_DIR=/path/to/Data ./link_data.sh [destination]
#    or: ./link_data.sh /path/to/Data [destination]
#
# The data are never added to git (linked_data/ is ignored). The LDC files
# can be downloaded from the LISA Data Challenge site; team submissions are
# not public and must be obtained from their authors.
set -euo pipefail

SOURCE_DIR="${1:-${CATPYLISA_DATA_DIR:-}}"
DEST_DIR="${2:-./linked_data}"

if [ -z "$SOURCE_DIR" ]; then
    echo "Error: give the data directory as first argument or set CATPYLISA_DATA_DIR." >&2
    exit 2
fi

SELECTED_ITEMS=(
    "apc-l2it"
    "Gee-moo"
    "Injection"
    "DATA_error_from_posterior"
    "erebor"
    "eth"
    "gb_light_catalog2.npy"
    "gb_light_catalog.npy"
    "LDC2_sangria_training_v2.h5"
    "LDC2_spritz_mbhb1_training_v1.h5"
    "msfc-montana"
    "reduced_1_yr.h5"
)

mkdir -p "$DEST_DIR"

for item in "${SELECTED_ITEMS[@]}"; do
    SOURCE_PATH="$SOURCE_DIR/$item"
    DEST_PATH="$DEST_DIR/$(basename "$item")"
    if [ ! -e "$SOURCE_PATH" ]; then
        echo "Missing, skipped: $SOURCE_PATH"
    elif [ -L "$DEST_PATH" ]; then
        echo "Link already exists: $DEST_PATH"
    else
        ln -s "$SOURCE_PATH" "$DEST_PATH"
        echo "Linked: $DEST_PATH -> $SOURCE_PATH"
    fi
done
