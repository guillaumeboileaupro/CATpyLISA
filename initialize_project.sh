#!/bin/bash

BASE_DIR=${CATpyLISA_BASEDIR:-$(pwd)}
DATA_DIR="$BASE_DIR/data"
CONFIG_FILE="$BASE_DIR/config.yaml"
DEFAULT_FILE="$DATA_DIR/default_datafile.h5"

echo "Base Directory: $BASE_DIR"
echo "Data Directory: $DATA_DIR"
echo "Config File: $CONFIG_FILE"
echo "Default File: $DEFAULT_FILE"

if [ ! -d "$DATA_DIR" ]; then
    echo "Creating data directory at $DATA_DIR"
    mkdir -p "$DATA_DIR"
else
    echo "Data directory already exists at $DATA_DIR"
fi

if [ ! -f "$DEFAULT_FILE" ]; then
    echo "Downloading default file to $DEFAULT_FILE"
    curl -o "$DEFAULT_FILE" "https://example.com/default_datafile.h5"
else
    echo "Default file already exists at $DEFAULT_FILE"
fi

if [ ! -f "$CONFIG_FILE" ]; then
    echo "Creating configuration file at $CONFIG_FILE"
    cat <<EOL > "$CONFIG_FILE"
base_dir: $BASE_DIR
data_dir: $DATA_DIR
default_file: $DEFAULT_FILE
EOL
    echo "Configuration file created."
else
    echo "Configuration file already exists at $CONFIG_FILE"
fi

echo "Initialization complete."

