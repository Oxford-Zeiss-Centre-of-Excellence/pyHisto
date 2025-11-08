#!/bin/bash

# Docker Development Environment Setup Script for pyHisto
# This script builds and runs an interactive development container with mounted source code

set -e  # Exit on error

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

# Configuration
IMAGE_NAME="pyhisto:latest"
CONTAINER_NAME="pyhisto-dev-shell"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(dirname "$SCRIPT_DIR")"

# Default data directory (can be overridden)
DATA_DIR="${DATA_DIR:-}"

echo -e "${GREEN}=== pyHisto Docker Development Environment Setup ===${NC}"
echo ""

# Function to check if Docker is running
check_docker() {
    if ! docker info > /dev/null 2>&1; then
        echo -e "${RED}Error: Docker is not running. Please start Docker and try again.${NC}"
        exit 1
    fi
    echo -e "${GREEN}✓ Docker is running${NC}"
}

# Function to build the Docker image
build_image() {
    echo -e "${YELLOW}Building Docker image: $IMAGE_NAME${NC}"
    cd "$PROJECT_ROOT"

    if docker build -t "$IMAGE_NAME" .; then
        echo -e "${GREEN}✓ Docker image built successfully${NC}"
    else
        echo -e "${RED}Error: Failed to build Docker image${NC}"
        exit 1
    fi
}

# Function to check if image exists
image_exists() {
    docker image inspect "$IMAGE_NAME" > /dev/null 2>&1
}

# Function to stop existing container
stop_existing_container() {
    if docker ps -a --format '{{.Names}}' | grep -q "^${CONTAINER_NAME}$"; then
        echo -e "${YELLOW}Stopping existing container: $CONTAINER_NAME${NC}"
        docker stop "$CONTAINER_NAME" > /dev/null 2>&1 || true
        docker rm "$CONTAINER_NAME" > /dev/null 2>&1 || true
        echo -e "${GREEN}✓ Existing container removed${NC}"
    fi
}

# Main execution
main() {
    # Check Docker
    check_docker

    # Check if image exists, if not build it
    if ! image_exists; then
        echo -e "${YELLOW}Image $IMAGE_NAME not found. Building...${NC}"
        build_image
    else
        echo -e "${GREEN}✓ Docker image $IMAGE_NAME found${NC}"
        read -p "Do you want to rebuild the image? (y/N): " -n 1 -r
        echo
        if [[ $REPLY =~ ^[Yy]$ ]]; then
            build_image
        fi
    fi

    # Stop existing container if running
    stop_existing_container

    # Prepare volume mounts
    VOLUME_ARGS=(
        -v "$PROJECT_ROOT/pyHisto:/app/pyHisto"
        -v "$PROJECT_ROOT/tests:/app/tests"
        -v "$PROJECT_ROOT/notebooks:/app/notebooks"
    )

    # Add data directory if specified
    if [ -n "$DATA_DIR" ]; then
        if [ -d "$DATA_DIR" ]; then
            VOLUME_ARGS+=(-v "$DATA_DIR:/data")
            echo -e "${GREEN}✓ Data directory will be mounted: $DATA_DIR${NC}"
        else
            echo -e "${YELLOW}Warning: Data directory not found: $DATA_DIR${NC}"
            echo -e "${YELLOW}Container will start without /data mount${NC}"
        fi
    else
        echo -e "${YELLOW}No DATA_DIR specified. Set DATA_DIR environment variable to mount data.${NC}"
        echo -e "${YELLOW}Example: DATA_DIR=/path/to/data $0${NC}"
    fi

    echo ""
    echo -e "${GREEN}Starting interactive development container...${NC}"
    echo -e "${GREEN}Container name: $CONTAINER_NAME${NC}"
    echo -e "${YELLOW}Available commands inside container:${NC}"
    echo -e "${YELLOW}  - pixi run test        # Run tests${NC}"
    echo -e "${YELLOW}  - pixi run jupyter     # Start Jupyter Lab${NC}"
    echo -e "${YELLOW}  - pixi run python      # Run Python scripts${NC}"
    echo -e "${YELLOW}  - exit                 # Exit container${NC}"
    echo ""

    # Run the container
    docker run -it --rm \
        --name "$CONTAINER_NAME" \
        "${VOLUME_ARGS[@]}" \
        "$IMAGE_NAME" \
        /bin/bash
}

# Run main function
main
