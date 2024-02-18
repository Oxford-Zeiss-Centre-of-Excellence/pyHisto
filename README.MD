# pyHisto

Python package for large whole slide image scanning processing.

## Installation

### From source
Create python virtual environment, recommended [miniforge](https://github.com/conda-forge/miniforge?tab=readme-ov-file#download) over Anaconda.
```bash
git clone https://github.com/Oxford-Zeiss-Centre-of-Excellence/pyHisto
mamba env create -f environment.yml
pip install -e .
```

## Examples
Examples are available in [notebooks](./notebooks/) folder.

## Reference

## TODO
- Plotting tools
- Correct pixel size in pyramidal output layers, currently only top layer get correct value