# pyHisto

Python package for large whole slide image scanning processing.

## Installation

### From source
Create python virtual environment, recommended [miniforge](https://github.com/conda-forge/miniforge?tab=readme-ov-file#download) over Anaconda.
```bash
git clone https://github.com/Oxford-Zeiss-Centre-of-Excellence/pyHisto
mamba env create -f environment.yml

# for users
pip install .

# for developers (editable install)
pip install -e .
```
#### Notes for Cluster Installation
On some clusters the histomicstk wheels (and their GDAL dependency) are not available via pip by default. Two safe approaches:

Option A — recommended (install system/conda GDAL first)
```bash
# create / activate environment
mamba create -n collagen_quant python=3.10 -y
mamba activate collagen_quant

# install GDAL and system libs from conda-forge
mamba install -c conda-forge gdal libgdal -y

# install Python requirements without modifying the repo file, then install histomicstk from the wheel index
# (either edit requirements.txt to remove histomicstk or install requirements excluding it)
pip install -r requirements.txt
pip install "histomicstk>=1.2.0" --find-links https://girder.github.io/large_image_wheels
```

Option B — if you prefer not to edit files (safe temporary workaround)
```bash
# create a temporary requirements file that excludes histomicstk
grep -v -E '^histomicstk' requirements.txt > /tmp/req_no_hist.txt

# install everything else, then install histomicstk from the wheel index
pip install -r /tmp/req_no_hist.txt
pip install "histomicstk>=1.2.0" --find-links https://girder.github.io/large_image_wheels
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

## Reference
- [https://towardsdatascience.com/microscopy-stain-variations-and-how-to-estimate-them-baca29f57ee9](https://towardsdatascience.com/microscopy-stain-variations-and-how-to-estimate-them-baca29f57ee9)
- [Stain estimation on microscopy whole slide images](https://towardsdatascience.com/stain-estimation-on-microscopy-whole-slide-images-2b5a57062268)
- Bertram, C. A., et al. (2019). [A large-scale dataset for mitotic figure assessment on whole slide images of canine cutaneous mast cell tumor.](https://www.nature.com/articles/s41597-019-0290-4) Scientific Data, 6 (274), 1–9.
- Macenko, Marc, et al. [A method for normalizing histology slides for quantitative analysis](https://ieeexplore.ieee.org/document/5193250)” (2009) **IEEE International Symposium on Biomedical Imaging: From Nano to Macro.
- [QuPath: Tutorial on Separating stains](https://qupath.readthedocs.io/en/stable/docs/tutorials/separating_stains.html)

## TODO
- Plotting tools
- Correct pixel size in pyramidal output layers, currently only top layer get correct value