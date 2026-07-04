!/bin/bash
SOURCE_DIR="/home/gboileau/Documents/Postdoc/Data"
DEST_DIR="./linked_data"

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

echo "Setting up symbolic links and Git LFS tracking for selected items..."

mkdir -p "$DEST_DIR"

for item in "${SELECTED_ITEMS[@]}"; do
    SOURCE_PATH="$SOURCE_DIR/$item"
    DEST_PATH="$DEST_DIR/$(basename "$item")"

    if [ -e "$SOURCE_PATH" ]; then
        if [ -L "$DEST_PATH" ]; then
            echo "Symbolic link already exists: $DEST_PATH"
        else
            ln -s "$SOURCE_PATH" "$DEST_PATH"
            echo "Symbolic link created: $DEST_PATH -> $SOURCE_PATH"
        fi
    else
        echo "Error: $SOURCE_PATH does not exist! Skipping..."
    fi
done

for item in "${SELECTED_ITEMS[@]}"; do
    if [ -f "$SOURCE_DIR/$item" ]; then
        git lfs track "$DEST_DIR/$(basename "$item")"
        echo "Git LFS is now tracking: $DEST_DIR/$(basename "$item")"
    fi
done

echo "Adding .gitattributes to Git..."
git add .gitattributes
git commit -m "Configure Git LFS for selected items" || echo "No changes to commit for .gitattributes"

echo "Setup completed. Files are tracked by Git LFS but not included in commits."


