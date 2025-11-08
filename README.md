# pyHisto

Python package for large whole slide image scanning processing.

## Installation

### Using Pixi (Recommended)

[Pixi](https://pixi.sh) is a fast, cross-platform package manager that handles both conda and PyPI packages. This is the recommended method for setting up the pyHisto environment.

```bash
# Install pixi if you haven't already
curl -fsSL https://pixi.sh/install.sh | bash

# Clone the repository
git clone https://github.com/Oxford-Zeiss-Centre-of-Excellence/pyHisto
cd pyHisto

# Install dependencies and the package
pixi install
pixi run install

# Run tests
pixi run test
```

### Using Docker

A Dockerfile is provided that builds a pixi environment for the project:

```bash
# Build the Docker image
docker build -t pyhisto:latest .

# Run the container with a test file mounted
docker run -it -v /path/to/your/data:/data pyhisto:latest

# Inside the container, run tests
pixi run test
```

#### Docker Development Setup

For development work with Docker, you can mount your local source code to enable live code changes. The container will use the pixi environment from the image, but run your mounted code.

**Quick Start with Helper Scripts:**

```bash
# For interactive development shell
./scripts/container_dev.sh

# For Jupyter Lab development
./scripts/container_dev_jupyter.sh

# With custom data directory
DATA_DIR=/path/to/your/data ./scripts/container_dev_jupyter.sh
```

The helper scripts automatically:
- Check if Docker is running
- Build the image if it doesn't exist
- Prompt to rebuild if image exists
- Mount source code directories for live editing
- Clean up existing containers
- Provide helpful status messages

**Manual Docker Commands:**

If you prefer to run Docker commands manually:

```bash
# Build the image
docker build -t pyhisto:latest .

# Run with source code mounted for development
# This overlays your local code on top of the image's code
docker run -it \
  -v $(pwd)/pyHisto:/app/pyHisto \
  -v $(pwd)/tests:/app/tests \
  -v $(pwd)/notebooks:/app/notebooks \
  -v /path/to/your/data:/data \
  pyhisto:latest

# Inside the container, you can:
# - Run tests: pixi run test
# - Start Jupyter: pixi run jupyter
# - Run Python scripts: pixi run python your_script.py
# - Any changes to mounted files are immediately reflected
```

#### Running Jupyter in Docker

The easiest way is to use the helper script (see Docker Development Setup above):

```bash
./scripts/container_dev_jupyter.sh
```

Or manually:

```bash
docker run -it \
  -p 8888:8888 \
  -v $(pwd)/notebooks:/app/notebooks \
  -v /path/to/your/data:/data \
  pyhisto:latest \
  pixi run jupyter

# Access Jupyter at http://localhost:8888
# The token will be displayed in the terminal output
```

For more details on Jupyter development, see [notebooks/README.MD](./notebooks/README.MD).

### From source (Traditional method)
Create python virtual environment, recommended [miniforge](https://github.com/conda-forge/miniforge?tab=readme-ov-file#download) over Anaconda.
```bash
git clone https://github.com/Oxford-Zeiss-Centre-of-Excellence/pyHisto
mamba env create -f environment.yml

# for users
pip install .

# for developers (editable install)
pip install -e .
```

### Development Installation
For development work, install in editable mode with all dependencies:

```bash
# Clone the repository
git clone https://github.com/Oxford-Zeiss-Centre-of-Excellence/pyHisto
cd pyHisto

# Create and activate a conda environment (optional but recommended)
mamba create -n pyhisto python=3.11
mamba activate pyhisto

# Install dependencies
pip install -r requirements.txt

# Install package in editable mode
pip install -e .
```

This allows you to make changes to the code and have them immediately reflected without reinstalling the package.

## Examples
Examples are available in [notebooks](./notebooks/) folder.

For interactive development with Jupyter in Docker, see [notebooks/README.MD](./notebooks/README.MD).

## Reference
- [https://towardsdatascience.com/microscopy-stain-variations-and-how-to-estimate-them-baca29f57ee9](https://towardsdatascience.com/microscopy-stain-variations-and-how-to-estimate-them-baca29f57ee9)
- [Stain estimation on microscopy whole slide images](https://towardsdatascience.com/stain-estimation-on-microscopy-whole-slide-images-2b5a57062268)
- Bertram, C. A., et al. (2019). [A large-scale dataset for mitotic figure assessment on whole slide images of canine cutaneous mast cell tumor.](https://www.nature.com/articles/s41597-019-0290-4) Scientific Data, 6 (274), 1–9.
- Macenko, Marc, et al. [A method for normalizing histology slides for quantitative analysis](https://ieeexplore.ieee.org/document/5193250)” (2009) **IEEE International Symposium on Biomedical Imaging: From Nano to Macro.
- [QuPath: Tutorial on Separating stains](https://qupath.readthedocs.io/en/stable/docs/tutorials/separating_stains.html)

## TODO
- Plotting tools
- Correct pixel size in pyramidal output layers, currently only top layer get correct value