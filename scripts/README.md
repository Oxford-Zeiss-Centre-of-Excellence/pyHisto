# Development Scripts

This directory contains helper scripts for Docker-based development workflows.

## Available Scripts

### `container_dev.sh`

Interactive development shell with mounted source code.

**Usage:**
```bash
./scripts/container_dev.sh

# With custom data directory
DATA_DIR=/path/to/your/data ./scripts/container_dev.sh
```

**Features:**
- Opens an interactive bash shell inside the container
- Mounts `pyHisto/`, `tests/`, and `notebooks/` directories
- Automatically builds image if not present
- Prompts to rebuild if image exists
- All code changes are immediately reflected

**Inside the container:**
```bash
pixi run test              # Run tests
pixi run jupyter           # Start Jupyter Lab
pixi run python script.py  # Run Python scripts
```

### `container_dev_jupyter.sh`

Jupyter Lab development environment with mounted source code.

**Usage:**
```bash
./scripts/container_dev_jupyter.sh

# With custom data directory
DATA_DIR=/path/to/your/data ./scripts/container_dev_jupyter.sh
```

**Features:**
- Starts Jupyter Lab on port 8888
- Mounts `pyHisto/`, `tests/`, and `notebooks/` directories
- Automatically builds image if not present
- Prompts to rebuild if image exists
- All code changes are immediately reflected
- Access at http://localhost:8888 (token displayed in terminal)

## Environment Variables

### `DATA_DIR`

Optional path to a data directory to mount at `/data` inside the container.

**Example:**
```bash
DATA_DIR=/Users/jacky/Data/my-project ./scripts/container_dev_jupyter.sh
```

## How It Works

Both scripts:

1. Check if Docker is running
2. Check if the `pyhisto:latest` image exists
3. If image doesn't exist: build it automatically
4. If image exists: prompt whether to rebuild
5. Stop and remove any existing container with the same name
6. Mount source code directories as volumes
7. Optionally mount data directory if `DATA_DIR` is set
8. Start the container with appropriate command

**Key Design Choice:** The scripts mount only specific directories (`pyHisto`, `tests`, `notebooks`) rather than the entire project root. This prevents overwriting the `/app/.pixi` directory in the container, which contains all the installed dependencies.

## Troubleshooting

**Docker not running:**
```
Error: Docker is not running. Please start Docker and try again.
```
Solution: Start Docker Desktop and try again.

**Permission denied:**
```bash
chmod +x scripts/container_dev.sh
chmod +x scripts/container_dev_jupyter.sh
```

**Port 8888 already in use:**
Stop any existing Jupyter instances or modify `JUPYTER_PORT` in the script.

**Data directory not found:**
The script will warn but continue without mounting `/data`. Check your `DATA_DIR` path.
