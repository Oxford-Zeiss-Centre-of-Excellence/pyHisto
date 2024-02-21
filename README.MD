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

# for developers
pip install -e .
```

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