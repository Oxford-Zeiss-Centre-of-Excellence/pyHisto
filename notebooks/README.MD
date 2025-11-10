# Jupyter Notebooks for pyHisto Development

This directory contains Jupyter notebooks for testing and developing pyHisto functionality in a Docker environment.

## Setup: Running Jupyter Server in Docker

### 1. Build the Docker Image (if not already built)

```bash
docker build -t pyhisto:latest .
```

### 2. Start Jupyter Server in Docker Container

#### Option A: Using pixi task (recommended)
```bash
docker run -it --rm \
  -p 8888:8888 \
  -v "/Users/jacky/Data/Nan/Nan_Fast_Green_PSR_Staining/split_scene:/data" \
  -v "/Users/jacky/Projects/pyHisto:/app" \
  pyhisto:latest \
  pixi run jupyter
```

#### Option B: Direct jupyter command
```bash
docker run -it --rm \
  -p 8888:8888 \
  -v "/Users/jacky/Data/Nan/Nan_Fast_Green_PSR_Staining/split_scene:/data" \
  -v "/Users/jacky/Projects/pyHisto:/app" \
  pyhisto:latest \
  jupyter lab --ip=0.0.0.0 --port=8888 --no-browser --allow-root
```

**Notes:**
- Adjust the data volume mount path (`-v "/path/to/your/data:/data"`) to your CZI files location
- The pyHisto project is mounted to `/app` for live code editing (overwrites the built-in code)
- Port 8888 is exposed for Jupyter access
- Use `pixi run notebook` instead of `pixi run jupyter` if you prefer classic Jupyter Notebook

### 3. Get the Jupyter Token

After starting the container, you'll see output like:

```
[C 2024-01-01 12:00:00.000 ServerApp]

    To access the server, open this file in a browser:
        file:///root/.local/share/jupyter/runtime/jpserver-1-open.html
    Or copy and paste one of these URLs:
        http://127.0.0.1:8888/lab?token=abc123def456...
```

Copy the full URL with the token (the `http://127.0.0.1:8888...` line).

### 4. Connect VS Code to the Jupyter Server

#### Method A: Using Command Palette
1. Open Command Palette in VS Code: `Cmd+Shift+P` (Mac) or `Ctrl+Shift+P` (Windows/Linux)
2. Type and select: **"Jupyter: Specify Jupyter Server for Connections"**
3. Choose **"Existing"**
4. Paste the full URL with token: `http://127.0.0.1:8888/?token=abc123...`
5. VS Code will now connect to the Docker Jupyter server

#### Method B: From a Notebook
1. Open or create a `.ipynb` file in VS Code
2. Click **"Select Kernel"** in the top right corner
3. Choose **"Existing Jupyter Server"**
4. Enter the Jupyter server URL with token
5. Select the Python kernel from the Docker environment

### 5. Using pyHisto in Notebooks

Once connected, you can use pyHisto in your notebooks:

```python
import sys
# Add the mounted pyHisto path (if using volume mount for live editing)
sys.path.insert(0, '/app')

from pyHisto.io import czi_read
from bioio import BioImage

# Your CZI file path (mounted at /data)
czi_path = "/data/your_file.czi"

# Load image
image_data = czi_read(czi_path, channel=-1, scene=0, parallel=True)
print(f"Image shape: {image_data.shape}")
```

**Note:** If you mounted the pyHisto directory to `/app`, the path is already in the Python path, so `sys.path.insert` is optional.

## Testing RGB Mosaic Tile Loading

Example notebook for testing the parallel tile loader with RGB mosaic CZI files:

```python
# Inspect image dimensions
image = BioImage(czi_path, reconstruct_mosaic=False, use_aicspylibczi=True)

print(f"Dimensions: {image.dims}")
print(f"Order: {image.dims.order}")
print(f"Mosaic tiles: {image.dims.M if 'M' in image.dims.order else 'None'}")

# Check for C and S dimensions
if 'C' in image.dims.order and 'S' in image.dims.order:
    print(f"RGB Mosaic detected: C={image.dims.C}, S={image.dims.S}")

# Test parallel loading
result = czi_read(czi_path, channel=-1, scene=0, parallel=True, n_workers=4)
print(f"Result shape: {result.shape}")  # Expected: (width, height, 3) for RGB
```

## Troubleshooting

### Port Already in Use
If port 8888 is already in use, change it:

```bash
docker run -it --rm \
  -p 8889:8888 \
  ...
  jupyter lab --ip=0.0.0.0 --port=8888 --no-browser --allow-root
```

Then use `http://127.0.0.1:8889/?token=...` to connect.

### Cannot Connect from VS Code
1. Ensure the Docker container is still running
2. Check the token hasn't expired (restart the container if needed)
3. Verify the port mapping is correct (`docker ps` to check)
4. Make sure VS Code Jupyter extension is installed

### Path Issues
- Data files should be accessed via `/data/filename.czi` (the mounted path)
- pyHisto code is at `/pyHisto` inside the container
- Use absolute paths inside the container

## Benefits of This Setup

- **Live Code Editing**: Edit pyHisto source code locally, changes are immediately available in the container
- **Interactive Debugging**: Test functions step-by-step in Jupyter cells
- **Environment Isolation**: All dependencies are in the Docker container
- **Easy Data Access**: Mount any data directory you need for testing
- **VS Code Integration**: Full VS Code features (IntelliSense, debugging, etc.)
